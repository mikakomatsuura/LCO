#!/usr/bin/env python3
"""Reduce selected M1 FITS observations with WCS alignment and stacking."""

import re
import shutil
import tempfile
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import CCDData, Combiner, wcs_project


source_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/M1/all_data')
reduced_base_dir = Path('/Users/mikako/work/teaching/2026_ObsTech/LCO/data/M1/reduced')

# date, filter, telescope size, instrument and expected frame count, exposure in seconds
observations = [
    ('2016-10-26', 'H-Alpha', '2m', [('fs02', 50)], 4500),
    ('2016-10-27', 'H-Alpha', '2m', [('fs01', 25), ('fs02', 10)], 3150),
    ('2016-10-28', 'H-Alpha', '2m', [('fs02', 21)], 1890),
    ('2016-11-01', 'H-Alpha', '2m', [('fs01', 10), ('fs02', 20)], 2700),
    ('2016-11-04', 'H-Alpha', '2m', [('fs02', 20)], 1800),
    ('2024-12-02', 'H-Alpha', '0p4m', [('sq40', 5)], 1000),
    ('2024-12-04', 'H-Alpha', '0p4m', [('sq40', 5)], 1500),
    ('2018-12-30', 'OIII', '2m', [('fs02', 2)], 120),
    ('2024-12-02', 'OIII', '0p4m', [('sq33', 1), ('sq40', 5)], 1200),
    ('2024-12-04', 'OIII', '0p4m', [('sq40', 5)], 1500),
    ('2024-12-02', 'SII', '0p4m', [('sq33', 1), ('sq40', 5)], 1200),
    ('2024-12-04', 'SII', '0p4m', [('sq40', 5)], 1500),
]


def select_observations():
    """Find and validate the requested exposures before creating output."""
    selected = []
    for date, filter_name, telescope, instruments, expected_exposure in observations:
        files = []
        exposure_times = []
        date_code = date.replace('-', '')
        aperture = '0m4' if telescope == '0p4m' else '2m0'
        for instrument, expected_count in instruments:
            pattern = re.compile(
                rf'[a-z]{{3}}{aperture}\d+-{instrument}-{date_code}-'
                r'\d+-e91\.fits(?:\.fz)?'
            )
            matching_files = []
            for path in sorted(source_dir.glob(f'*-{instrument}-{date_code}-*-e91.fits*')):
                if not pattern.fullmatch(path.name):
                    continue
                with fits.open(path) as hdus:
                    header = hdus[1].header
                    if header.get('FILTER') != filter_name:
                        continue
                    exposure = float(header['EXPTIME'])
                    if exposure <= 0 or not WCS(header).has_celestial:
                        raise ValueError(f'Invalid exposure or celestial WCS: {path}')
                matching_files.append(path)
                exposure_times.append(exposure)
            if len(matching_files) != expected_count:
                raise ValueError(
                    f'{date} {filter_name} {instrument}: expected {expected_count} '
                    f'files, found {len(matching_files)}'
                )
            files.extend(matching_files)
        if not np.isclose(sum(exposure_times), expected_exposure):
            raise ValueError(f'{date} {filter_name}: unexpected total exposure')
        if not all(np.isclose(exposure, exposure_times[0]) for exposure in exposure_times):
            raise ValueError(f'{date} {filter_name}: unequal exposures cannot be averaged directly')
        selected.append((date, filter_name, telescope, instruments, files, exposure_times))
    return selected


def combine_tiles(projected_data, projected_mask, tile_rows=64):
    """Apply the original combination methods in bounded-memory row tiles."""
    n_frames, height, width = projected_data.shape
    average = np.empty((height, width), dtype=np.float64)
    median = np.empty((height, width), dtype=np.float64)
    for start in range(0, height, tile_rows):
        end = min(start + tile_rows, height)
        ccds = [
            CCDData(projected_data[i, start:end], mask=projected_mask[i, start:end], unit=u.adu)
            for i in range(n_frames)
        ]
        clipped = Combiner(ccds)
        clipped.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
        average[start:end] = np.ma.filled(clipped.average_combine().data, np.nan)
        median[start:end] = np.ma.filled(Combiner(ccds).median_combine().data, np.nan)
    return average, median


def reduce_observation(date, filter_name, telescope, instruments, files, exposure_times):
    """Align the selected exposures, then write average and median stacks."""
    output_dir = reduced_base_dir / f'{telescope}_{filter_name}_{date}'
    output_dir.mkdir(parents=True, exist_ok=True)
    for path in files:
        destination = output_dir / path.name
        if not destination.exists():
            shutil.copy2(path, destination)

    reference_header = fits.getheader(files[0], 1)
    reference_wcs = WCS(reference_header)
    shape = (reference_header['NAXIS2'], reference_header['NAXIS1'])
    print(f'{date} {filter_name}: aligning {len(files)} frames', flush=True)

    with tempfile.TemporaryDirectory(prefix='m1-reprojection-') as temp_dir:
        data = np.memmap(Path(temp_dir) / 'data.bin', mode='w+', dtype=np.float64,
                         shape=(len(files), *shape))
        mask = np.memmap(Path(temp_dir) / 'mask.bin', mode='w+', dtype=np.bool_,
                         shape=(len(files), *shape))
        for index, path in enumerate(files):
            with fits.open(path, memmap=False) as hdus:
                header = hdus[1].header.copy()
                ccd = CCDData(hdus[1].data, meta=header, unit=u.adu, wcs=WCS(header))
                projected = wcs_project(ccd, reference_wcs, target_shape=shape)
                data[index] = projected.data
                mask[index] = projected.mask if projected.mask is not None else False
            if (index + 1) % 10 == 0 or index + 1 == len(files):
                print(f'  Aligned {index + 1}/{len(files)}', flush=True)

        average, median = combine_tiles(data, mask)
        del data, mask

    codes = ','.join(instrument for instrument, _ in instruments)
    for filename, image, method in (
        ('stacked_image_sigma_clipped.fits', average, 'Sigma-clipped average'),
        ('stacked_image_median.fits', median, 'Median'),
    ):
        header = reference_header.copy()
        header['EXPTIME'] = sum(exposure_times)
        for key in ('EXP_TIME', 'EXPOSURE', 'ITIME'):
            if key in header:
                header[key] = float(header[key]) * len(files)
        header['NCOMBINE'] = len(files)
        header['REDUCEDAT'] = 'M1'
        header['REDFILT'] = (filter_name, 'Filter name from FITS header')
        header['REDFCOD'] = (codes, 'Instrument codes used')
        header['HISTORY'] = f'{method} of {len(files)} WCS-aligned frames.'
        header['HISTORY'] = f'Reference WCS and other metadata from {files[0].name}.'
        if method == 'Sigma-clipped average':
            header['HISTORY'] = 'Sigma-clipping: low=2 sigma, high=10 sigma.'
        fits.PrimaryHDU(data=image, header=header).writeto(output_dir / filename, overwrite=True)
        print(f'  Wrote {output_dir / filename}', flush=True)


if __name__ == '__main__':
    for observation in select_observations():
        reduce_observation(*observation)
