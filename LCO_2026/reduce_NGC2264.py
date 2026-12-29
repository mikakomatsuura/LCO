#!/usr/bin/env python3
"""Create nightly and cross-date NGC 2264 stacks in uncalibrated ADU/s."""

import re
import shutil
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import CCDData, Combiner, wcs_project


source_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2264/all_data')
reduced_base_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2264/reduced')
filename_pattern = re.compile(
    r'[a-z]{3}(?P<telescope>\d+m\d+)-(?P<code>\w+)-(?P<date>\d{8})-\d+-e91\.fits(?:\.fz)?'
)


@dataclass(frozen=True)
class Image:
    path: Path
    date: str
    filter_name: str
    telescope_name: str
    codes: tuple[str, ...]
    exposure: float
    shape: tuple[int, int]
    frame_count: int = 1


def discover_images():
    """Validate all source headers before starting any reduction."""
    images = []
    for path in sorted(source_dir.iterdir()):
        if not path.name.endswith(('.fits', '.fits.fz')):
            continue
        match = filename_pattern.fullmatch(path.name)
        if match is None:
            raise ValueError(f'Unexpected FITS filename: {path}')
        telescope_name = {
            '0': '0p4m',
            '1': '1m',
            '2': '2m',
        }.get(match.group('telescope')[0])
        if telescope_name is None:
            raise ValueError(f'Unsupported telescope code in filename: {path}')
        with fits.open(path) as hdus:
            header = hdus[1].header
            exposure = float(header['EXPTIME'])
            filter_name = str(header['FILTER']).strip()
            target = str(header.get('OBJECT', '')).replace(' ', '').upper()
            if (
                target not in {'NGC2264', 'CHRISTMASTREECLUSTER'}
                or header.get('INSTRUME') != match.group('code')
                or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9+.-]*', filter_name)
                or not np.isfinite(exposure)
                or exposure <= 0
                or not WCS(header).has_celestial
                or header['NAXIS'] != 2
            ):
                raise ValueError(f'Invalid target, instrument, filter, exposure, image or WCS: {path}')
            shape = (header['NAXIS2'], header['NAXIS1'])
        date_code = match.group('date')
        date = f'{date_code[:4]}-{date_code[4:6]}-{date_code[6:]}'
        images.append(
            Image(path, date, filter_name, telescope_name, (match.group('code'),), exposure, shape)
        )
    if not images:
        raise ValueError(f'No FITS files found in {source_dir}')
    return images


def combine_tiles(ccds, reference_wcs, shape, average, median):
    """Reproject and stack bounded row tiles on the reference WCS."""
    height, width = shape
    tile_rows = 64 if len(ccds) > 6 else 128
    for start in range(0, height, tile_rows):
        end = min(start + tile_rows, height)
        tile_wcs = reference_wcs.slice((slice(start, end), slice(None)))
        aligned = [wcs_project(ccd, tile_wcs, target_shape=(end - start, width)) for ccd in ccds]
        clipped = Combiner(aligned)
        clipped.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
        average[start:end] = np.ma.filled(clipped.average_combine().data, np.nan)
        median[start:end] = np.ma.filled(Combiner(aligned).median_combine().data, np.nan)
        if end == height or end // tile_rows % 10 == 0:
            print(f'  Combined rows {start + 1}-{end}/{height}', flush=True)


def stack_images(images, output_dir, input_rates=False, copy_originals=False):
    """Stack raw frames or nightly count-rate stacks on the largest input field."""
    reference = max(images, key=lambda image: image.shape[0] * image.shape[1])
    reference_header = fits.getheader(reference.path, 0 if input_rates else 1)
    reference_wcs = WCS(reference_header)
    output_dir.mkdir(parents=True, exist_ok=True)
    if copy_originals:
        for image in images:
            destination = output_dir / image.path.name
            if not destination.exists():
                shutil.copy2(image.path, destination)

    print(f'{output_dir}: combining {len(images)} inputs', flush=True)
    with tempfile.TemporaryDirectory(prefix='ngc2264-reprojection-') as temp_dir:
        ccds = []
        image_maps = []
        for index, image in enumerate(images):
            with fits.open(image.path, memmap=input_rates) as hdus:
                hdu = hdus[0 if input_rates else 1]
                header = hdu.header.copy()
                if input_rates:
                    if header.get('BUNIT') != 'adu s-1':
                        raise ValueError(f'Unexpected count-rate unit: {image.path}')
                    data = np.memmap(
                        Path(temp_dir) / f'input-{index}.bin', mode='w+',
                        dtype=np.float64, shape=image.shape,
                    )
                    data[:] = hdu.data
                else:
                    data = np.memmap(
                        Path(temp_dir) / f'input-{index}.bin', mode='w+',
                        dtype=np.float32, shape=image.shape,
                    )
                    np.divide(hdu.data, image.exposure, out=data)
                image_maps.append(data)
                ccds.append(CCDData(data, meta=header, unit=u.adu / u.s, wcs=WCS(header)))

        average = np.memmap(Path(temp_dir) / 'average.bin', mode='w+', dtype=np.float64, shape=reference.shape)
        median = np.memmap(Path(temp_dir) / 'median.bin', mode='w+', dtype=np.float64, shape=reference.shape)
        if len(images) == 1:
            average[:] = ccds[0].data
            median[:] = ccds[0].data
        else:
            combine_tiles(ccds, reference_wcs, reference.shape, average, median)

        for filename, data, method in (
            ('stacked_image_sigma_clipped.fits', average, 'Sigma-clipped average'),
            ('stacked_image_median.fits', median, 'Median'),
        ):
            header = reference_header.copy()
            header['EXPTIME'] = (sum(image.exposure for image in images), 'Total input exposure in seconds')
            header['BUNIT'] = 'adu s-1'
            header['NCOMBINE'] = (len(images), 'Number of images combined')
            header['NFRAMES'] = (sum(image.frame_count for image in images), 'Number of original frames')
            header['REDUCEDAT'] = 'NGC2264'
            header['REDFILT'] = (reference.filter_name, 'Filter name from FITS header')
            header['REDFCOD'] = (','.join(sorted({code for image in images for code in image.codes})),
                                 'Instrument codes used')
            if len(images) > 1:
                header['HISTORY'] = f'{method} of {len(images)} WCS-aligned inputs.'
            header['HISTORY'] = f'Reference WCS and metadata from {reference.path.name}.'
            header['HISTORY'] = 'Input count rates equally weighted; no photometric calibration.'
            if not input_rates:
                header['HISTORY'] = 'Each original input divided by its EXPTIME.'
            else:
                header['HISTORY'] = 'Inputs are nightly sigma-clipped average stacks.'
            if len(images) > 1 and method == 'Sigma-clipped average':
                header['HISTORY'] = 'Sigma-clipping: low=2 sigma, high=10 sigma.'
            if len(images) == 1:
                header['HISTORY'] = 'Single input; no statistical combination or clipping.'
            for image in images:
                label = f'{image.date}/{image.path.name}' if input_rates else image.path.name
                header['HISTORY'] = f'Input {label} EXPTIME={image.exposure}s'
            fits.PrimaryHDU(data=data, header=header).writeto(output_dir / filename, overwrite=True)
            print(f'  Wrote {output_dir / filename}', flush=True)
        del ccds, image_maps, data, average, median

    return Image(
        output_dir / 'stacked_image_sigma_clipped.fits',
        reference.date,
        reference.filter_name,
        reference.telescope_name,
        tuple(sorted({code for image in images for code in image.codes})),
        sum(image.exposure for image in images),
        reference.shape,
        sum(image.frame_count for image in images),
    )


def main():
    images = discover_images()
    nightly = defaultdict(list)
    filters = defaultdict(list)
    for image in images:
        nightly[(image.date, image.filter_name)].append(image)
        filters[image.filter_name].append(image)

    nightly_stacks = defaultdict(list)
    for (date, filter_name), group in sorted(nightly.items()):
        telescope_names = {image.telescope_name for image in group}
        if len(telescope_names) != 1:
            raise ValueError(
                f'Cannot name a mixed-telescope nightly group as one directory: '
                f'{date} {filter_name} ({sorted(telescope_names)})'
            )
        telescope_name = next(iter(telescope_names))
        stack = stack_images(
            group,
            reduced_base_dir / f'{telescope_name}_{filter_name}_{date}',
            copy_originals=True,
        )
        nightly_stacks[filter_name].append(stack)

    for filter_name, group in sorted(filters.items()):
        if len(nightly_stacks[filter_name]) < 2:
            print(f'{filter_name}: only one observing date; skipping cross-date stacks', flush=True)
            continue
        stack_images(group, reduced_base_dir / 'combined_original_frames' / filter_name)
        stack_images(
            nightly_stacks[filter_name],
            reduced_base_dir / 'combined_nightly_stacks' / filter_name,
            input_rates=True,
        )


if __name__ == '__main__':
    main()
