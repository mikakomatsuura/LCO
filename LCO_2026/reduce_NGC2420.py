#!/usr/bin/env python3
"""Reduce selected NGC 2420 frames as WCS-aligned ADU-per-second stacks."""

import shutil
import tempfile
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import CCDData, Combiner, wcs_project


source_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/all_data')
reduced_base_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced')

files_to_reduce = {
    f'{date}_{filter_name}_{code}': {
        'date': date,
        'filter': filter_name,
        'code': code,
        'files': [
            f'{telescope}-{code}-{date.replace("-", "")}-{first + offset + step:04d}-e91.fits.fz'
            for step in (0, 3, 6)
        ],
    }
    for date, telescope, code, first in [
        ('2023-04-04', 'ogg0m406', 'kb27', 74),
        ('2024-03-23', 'ogg0m455', 'sq30', 126),
        ('2025-08-31', 'ogg0m463', 'sq40', 194),
    ]
    for filter_name, offset in [('B', 0), ('V', 1), ('rp', 2)]
}


def validate_inputs():
    """Validate all requested files before writing any reduced images."""
    for observation in files_to_reduce.values():
        for filename in observation['files']:
            path = source_dir / filename
            with fits.open(path) as hdus:
                header = hdus[1].header
                exposure = float(header['EXPTIME'])
                if (
                    header.get('FILTER') != observation['filter']
                    or header.get('INSTRUME') != observation['code']
                    or str(header.get('OBJECT', '')).replace(' ', '').upper() != 'NGC2420'
                    or not np.isfinite(exposure)
                    or exposure <= 0
                    or not WCS(header).has_celestial
                ):
                    raise ValueError(f'Invalid target, filter, instrument, exposure, or WCS: {path}')


def combine_tiles(ccds, reference_wcs, shape, average, median, tile_rows=128):
    """Reproject and combine row tiles to limit memory use."""
    height, width = shape
    for start in range(0, height, tile_rows):
        end = min(start + tile_rows, height)
        tile_wcs = reference_wcs.slice((slice(start, end), slice(None)))
        aligned = [wcs_project(ccd, tile_wcs, target_shape=(end - start, width)) for ccd in ccds]
        clipped = Combiner(aligned)
        clipped.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
        average[start:end] = np.ma.filled(clipped.average_combine().data, np.nan)
        median[start:end] = np.ma.filled(Combiner(aligned).median_combine().data, np.nan)
        print(f'  Combined rows {start + 1}-{end}/{height}', flush=True)


def reduce_observation(observation):
    """Write sigma-clipped average and median stacks for one observation."""
    date, filter_name, code = observation['date'], observation['filter'], observation['code']
    files = [source_dir / name for name in observation['files']]
    ccds = []
    exposures = []
    for path in files:
        with fits.open(path, memmap=False) as hdus:
            header = hdus[1].header.copy()
            exposure = float(header['EXPTIME'])
            data = hdus[1].data.copy()
            np.divide(data, exposure, out=data)
            ccds.append(CCDData(data, meta=header, unit=u.adu / u.s, wcs=WCS(header)))
            exposures.append(exposure)

    reference_header = ccds[0].header.copy()
    reference_wcs = ccds[0].wcs
    shape = ccds[0].data.shape
    output_dir = reduced_base_dir / f'0p4m_{filter_name}_{date}_{code}'
    output_dir.mkdir(parents=True, exist_ok=True)
    for path in files:
        destination = output_dir / path.name
        if not destination.exists():
            shutil.copy2(path, destination)

    print(f'{date} {filter_name} ({code}): combining {len(files)} frames', flush=True)
    with tempfile.TemporaryDirectory(prefix='ngc2420-reprojection-') as temp_dir:
        average = np.memmap(Path(temp_dir) / 'average.bin', mode='w+', dtype=np.float64, shape=shape)
        median = np.memmap(Path(temp_dir) / 'median.bin', mode='w+', dtype=np.float64, shape=shape)
        combine_tiles(ccds, reference_wcs, shape, average, median)

        for filename, image, method in (
            ('stacked_image_sigma_clipped.fits', average, 'Sigma-clipped average'),
            ('stacked_image_median.fits', median, 'Median'),
        ):
            header = reference_header.copy()
            header['EXPTIME'] = (sum(exposures), 'Total input exposure in seconds')
            header['BUNIT'] = 'adu s-1'
            header['NCOMBINE'] = len(files)
            header['REDUCEDAT'] = 'NGC2420'
            header['REDFILT'] = (filter_name, 'Filter name from FITS header')
            header['REDFCOD'] = (code, 'Instrument code from filename')
            header['HISTORY'] = f'{method} of {len(files)} WCS-aligned frames.'
            header['HISTORY'] = 'Each input divided by its EXPTIME; frames equally weighted.'
            if method == 'Sigma-clipped average':
                header['HISTORY'] = 'Sigma-clipping: low=2 sigma, high=10 sigma.'
            for path, exposure in zip(files, exposures):
                header['HISTORY'] = f'Input {path.name} EXPTIME={exposure}s'
            fits.PrimaryHDU(data=image, header=header).writeto(output_dir / filename, overwrite=True)
            print(f'  Wrote {output_dir / filename}', flush=True)
        del average, median


if __name__ == '__main__':
    validate_inputs()
    for observation in files_to_reduce.values():
        reduce_observation(observation)
