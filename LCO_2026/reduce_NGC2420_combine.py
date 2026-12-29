#!/usr/bin/env python3
"""Average coordinate-adjusted NGC 2420 stacks across observing dates."""

from contextlib import ExitStack
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import CCDData, wcs_project


reduced_base_dir = Path(
    '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced'
)
output_base_dir = reduced_base_dir / 'combined_across_dates'
tile_rows = 128

observations = {
    'B': [
        '0p4m_B_2024-03-23_sq30',
        '0p4m_B_2025-08-31_sq40',
    ],
    'rp': [
        '0p4m_rp_2023-04-04_kb27',
        '0p4m_rp_2024-03-23_sq30',
        '0p4m_rp_2025-08-31_sq40',
    ],
    'V': [
        '0p4m_V_2024-03-23_sq30',
        '0p4m_V_2025-08-31_sq40',
    ],
}

products = {
    'sigma_clipped': 'stacked_image_sigma_clipped_pos.fits',
    'median': 'stacked_image_median_pos.fits',
}


def input_path(observation, filename):
    return reduced_base_dir / observation / filename


def validate_inputs():
    """Check all requested stacks before writing any combined output."""
    for filter_name, directories in observations.items():
        for directory in directories:
            for product_name, filename in products.items():
                path = input_path(directory, filename)
                if not path.is_file():
                    raise FileNotFoundError(f'Missing {product_name} input: {path}')

                header = fits.getheader(path, 0)
                wcs = WCS(header)
                bunit = str(header.get('BUNIT', '')).lower().replace(' ', '')
                if (
                    str(header.get('FILTER', header.get('REDFILT', ''))).lower()
                    != filter_name.lower()
                    or str(header.get('OBJECT', '')).replace(' ', '').upper()
                    != 'NGC2420'
                    or bunit not in {'adus-1', 'adu/s'}
                    or header.get('NCOMBINE', 0) < 1
                    or not wcs.has_celestial
                    or header.get('NAXIS', 0) != 2
                ):
                    raise ValueError(f'Invalid filter, target, unit, image, or WCS: {path}')


def read_ccds(paths):
    """Open FITS images as rate-valued CCDData without copying mapped arrays."""
    stack = ExitStack()
    ccds = []
    headers = []
    try:
        for path in paths:
            hdus = stack.enter_context(fits.open(path, memmap=True))
            header = hdus[0].header.copy()
            data = hdus[0].data
            if data is None or data.ndim != 2:
                raise ValueError(f'Expected a 2D primary image: {path}')
            ccds.append(
                CCDData(data, meta=header, unit=u.adu / u.s, wcs=WCS(header))
            )
            headers.append(header)
    except Exception:
        stack.close()
        raise
    return stack, ccds, headers


def average_aligned_stacks(ccds, headers, reference_index, output_path, filter_name,
                           product_name):
    """WCS-align and equally average stacks in row tiles, preserving the full field."""
    reference_header = headers[reference_index].copy()
    reference_wcs = WCS(reference_header)
    shape = ccds[reference_index].data.shape
    image = np.full(shape, np.nan, dtype=np.float32)

    for start in range(0, shape[0], tile_rows):
        end = min(start + tile_rows, shape[0])
        target_wcs = reference_wcs.slice((slice(start, end), slice(None)))
        total = np.zeros((end - start, shape[1]), dtype=np.float64)
        count = np.zeros((end - start, shape[1]), dtype=np.uint16)

        for index, ccd in enumerate(ccds):
            if index == reference_index:
                tile = np.asarray(ccd.data[start:end], dtype=np.float64)
            else:
                projected = wcs_project(
                    ccd,
                    target_wcs,
                    target_shape=(end - start, shape[1]),
                )
                projected_data = np.ma.asarray(projected.data)
                tile = np.asarray(projected_data.filled(np.nan), dtype=np.float64)

            valid = np.isfinite(tile)
            total[valid] += tile[valid]
            count[valid] += 1

        np.divide(total, count, out=total, where=count > 0)
        image[start:end] = np.where(count > 0, total, np.nan).astype(np.float32)
        print(f'  Averaged rows {start + 1}-{end}/{shape[0]}', flush=True)

    exposures = [float(header['EXPTIME']) for header in headers]
    original_frames = [int(header['NCOMBINE']) for header in headers]
    reference_header['EXPTIME'] = (
        sum(exposures),
        'Sum of input stack exposure times in seconds',
    )
    reference_header['BUNIT'] = 'adu s-1'
    reference_header['NCOMBINE'] = len(ccds)
    reference_header['NFRAMES'] = sum(original_frames)
    reference_header['REDUCEDAT'] = 'NGC2420'
    reference_header['REDFILT'] = (filter_name, 'Filter name')
    reference_header['HISTORY'] = (
        f'Equal-weight average of {len(ccds)} date-level {product_name} stacks.'
    )
    reference_header['HISTORY'] = (
        'Inputs already in ADU/s; no additional exposure normalization applied.'
    )
    reference_header['HISTORY'] = (
        f'Reference WCS/field: {headers[reference_index].get("DATE-OBS", "largest input")}; '
        f'{shape[1]}x{shape[0]} pixels.'
    )
    for header in headers:
        reference_header['HISTORY'] = (
            f'Input {header.get("FILENAME", header.get("DATE-OBS", "stack"))}: '
            f'{header["EXPTIME"]}s, {header["NCOMBINE"]} frames.'
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fits.PrimaryHDU(data=image, header=reference_header).writeto(
        output_path, overwrite=True
    )
    print(f'  Wrote {output_path}', flush=True)


def combine_filter(filter_name, product_name, filename):
    """Average one product type for all selected dates in a filter."""
    paths = [
        input_path(directory, filename)
        for directory in observations[filter_name]
    ]
    stack, ccds, headers = read_ccds(paths)
    try:
        reference_index = max(
            range(len(ccds)),
            key=lambda index: ccds[index].data.shape[0] * ccds[index].data.shape[1],
        )
        print(
            f'{filter_name} {product_name}: averaging {len(paths)} date-level stacks; '
            f'reference is {paths[reference_index].parent.name}',
            flush=True,
        )
        output_path = (
            output_base_dir
            / filter_name
            / filename
        )
        average_aligned_stacks(
            ccds, headers, reference_index, output_path, filter_name, product_name
        )
    finally:
        stack.close()


def main():
    validate_inputs()
    for filter_name in observations:
        for product_name, filename in products.items():
            combine_filter(filter_name, product_name, filename)


if __name__ == '__main__':
    main()
