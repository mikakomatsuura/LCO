#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce selected NGC 772 FITS data files.
Performs proper jitter/dither combination with:
- WCS projection to align jittered images
- Sigma-clipping to remove cosmic rays and outliers
- Average combination of clipped frames
Copies original files to reduced data directory.
Based on methodology from jitter_NGC772.py
"""

from ccdproc import CCDData, wcs_project, Combiner
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
import numpy as np
import os
import shutil

# Paths
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC772/all_data/'
reduced_base_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC772/reduced/'

# Create reduced data directory
os.makedirs(reduced_base_dir, exist_ok=True)

# Files to reduce (from DETAILED_INDEX.txt):
# Original 0.4m observations:
# - 2021-01-23: 5 file(s) [0.4m[kb92]] - ip filter - Exposure: 57.2m
# - 2021-02-04: 5 file(s) [0.4m[kb92]] - zs filter - Exposure: 57.2m
# - 2021-02-05: 5 file(s) [0.4m[kb27]] - w filter - Exposure: 58.0m
#
# New 2.0m observations:
# - 2024-11-26: ep03 (ip), ep04 (gp), ep05 (zs), ep06 (gp), ep07 (rp), ep08 (ip), ep10 (zs)
# - 2024-12-04: ep02 (rp), ep03 (ip), ep04 (gp), ep05 (zs)
# - 2021-12-03: fs01 (ip)
# - 2022-01-14: fs01 (ip), kb95 (rp - 0.4m)

files_to_reduce = {
    '2021-01-23_ip_kb92': {
        'date': '2021-01-23',
        'filter': 'ip',
        'code': 'kb92',
        'files': [
            'elp0m411-kb92-20210123-0064-e91_pos.fits',
            'elp0m411-kb92-20210123-0065-e91_pos.fits',
            'elp0m411-kb92-20210123-0066-e91_pos.fits',
            'elp0m411-kb92-20210123-0067-e91_pos.fits',
            'elp0m411-kb92-20210123-0068-e91_pos.fits',
        ],
    },
    '2021-02-04_zs_kb92': {
        'date': '2021-02-04',
        'filter': 'zs',
        'code': 'kb92',
        'files': [
            'elp0m411-kb92-20210204-0073-e91.fits',
            'elp0m411-kb92-20210204-0074-e91.fits',
            'elp0m411-kb92-20210204-0075-e91.fits',
            'elp0m411-kb92-20210204-0076-e91.fits',
            'elp0m411-kb92-20210204-0077-e91.fits',
        ],
    },
    '2021-02-05_w_kb27': {
        'date': '2021-02-05',
        'filter': 'w',
        'code': 'kb27',
        'files': [
            'ogg0m406-kb27-20210205-0085-e91.fits',
            'ogg0m406-kb27-20210205-0086-e91.fits',
            'ogg0m406-kb27-20210205-0087-e91.fits',
            'ogg0m406-kb27-20210205-0088-e91.fits',
            'ogg0m406-kb27-20210205-0089-e91.fits',
        ],
    },
    # 2.0m telescope observations
    '2021-12-03_ip_fs01': {
        'date': '2021-12-03',
        'filter': 'ip',
        'code': 'fs01',
        'files': [
            'coj2m002-fs01-20211203-0061-e91_pos.fits',
            'coj2m002-fs01-20211203-0062-e91_pos.fits',
        ],
    },
    '2022-01-14_ip_fs01': {
        'date': '2022-01-14',
        'filter': 'ip',
        'code': 'fs01',
        'files': [
            'coj2m002-fs01-20220114-0065-e91_pos.fits',
            'coj2m002-fs01-20220114-0066-e91_pos.fits',
        ],
    },
    '2022-01-14_rp_kb95': {
        'date': '2022-01-14',
        'filter': 'rp',
        'code': 'kb95',
        'files': [
            'tfn0m414-kb95-20220114-0101-e91.fits',
            'tfn0m414-kb95-20220114-0102-e91.fits',
        ],
    },
    '2024-11-26_ip_ep03': {
        'date': '2024-11-26',
        'filter': 'ip',
        'code': 'ep03',
        'files': [
            'ogg2m001-ep03-20241126-0056-e91_pos.fits',
        ],
    },
    '2024-11-26_gp_ep04': {
        'date': '2024-11-26',
        'filter': 'gp',
        'code': 'ep04',
        'files': [
            'ogg2m001-ep04-20241126-0056-e91.fits',
        ],
    },
    '2024-11-26_zs_ep05': {
        'date': '2024-11-26',
        'filter': 'zs',
        'code': 'ep05',
        'files': [
            'ogg2m001-ep05-20241126-0056-e91.fits',
        ],
    },
    '2024-11-26_gp_ep06': {
        'date': '2024-11-26',
        'filter': 'gp',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20241126-0091-e91_pos.fits',
            'coj2m002-ep06-20241126-0092-e91_pos.fits',
            'coj2m002-ep06-20241126-0093-e91_pos.fits',
            'coj2m002-ep06-20241126-0094-e91_pos.fits',
        ],
    },
    '2024-11-26_rp_ep07': {
        'date': '2024-11-26',
        'filter': 'rp',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20241126-0096-e91_pos.fits',
            'coj2m002-ep07-20241126-0097-e91_pos.fits',
            'coj2m002-ep07-20241126-0098-e91_pos.fits',
            'coj2m002-ep07-20241126-0099-e91_pos.fits',
        ],
    },
    '2024-11-26_ip_ep08': {
        'date': '2024-11-26',
        'filter': 'ip',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20241126-0091-e91_pos.fits',
            'coj2m002-ep08-20241126-0092-e91_pos.fits',
            'coj2m002-ep08-20241126-0093-e91_pos.fits',
            'coj2m002-ep08-20241126-0094-e91_pos.fits',
        ],
    },
    '2024-11-26_zs_ep10': {
        'date': '2024-11-26',
        'filter': 'zs',
        'code': 'ep10',
        'files': [
            'coj2m002-ep10-20241126-0092-e91_pos.fits',
            'coj2m002-ep10-20241126-0093-e91_pos.fits',
            'coj2m002-ep10-20241126-0094-e91_pos.fits',
            'coj2m002-ep10-20241126-0095-e91_pos.fits',
        ],
    },
    '2024-12-04_rp_ep02': {
        'date': '2024-12-04',
        'filter': 'rp',
        'code': 'ep02',
        'files': [
            'ogg2m001-ep02-20241204-0056-e91_pos.fits',
            'ogg2m001-ep02-20241204-0060-e91_pos.fits',
            'ogg2m001-ep02-20241204-0063-e91_pos.fits',
            'ogg2m001-ep02-20241204-0065-e91_pos.fits',
        ],
    },
    '2024-12-04_ip_ep03': {
        'date': '2024-12-04',
        'filter': 'ip',
        'code': 'ep03',
        'files': [
            'ogg2m001-ep03-20241204-0055-e91_pos.fits',
            'ogg2m001-ep03-20241204-0059-e91_pos.fits',
            'ogg2m001-ep03-20241204-0062-e91_pos.fits',
            'ogg2m001-ep03-20241204-0064-e91_pos.fits',
        ],
    },
    '2024-12-04_gp_ep04': {
        'date': '2024-12-04',
        'filter': 'gp',
        'code': 'ep04',
        'files': [
            'ogg2m001-ep04-20241204-0055-e91_pos.fits',
            'ogg2m001-ep04-20241204-0059-e91_pos.fits',
            'ogg2m001-ep04-20241204-0062-e91_pos.fits',
            'ogg2m001-ep04-20241204-0064-e91_pos.fits',
        ],
    },
    '2024-12-04_zs_ep05': {
        'date': '2024-12-04',
        'filter': 'zs',
        'code': 'ep05',
        'files': [
            'ogg2m001-ep05-20241204-0055-e91_pos.fits',
            'ogg2m001-ep05-20241204-0059-e91_pos.fits',
            'ogg2m001-ep05-20241204-0062-e91_pos.fits',
            'ogg2m001-ep05-20241204-0064-e91_pos.fits',
        ],
    },
    # Combined 2024 2.0m observations (combining both 2024-11-26 and 2024-12-04)
    '2024_ip_combined_2m': {
        'date': '2024_combined',
        'filter': 'ip',
        'code': 'combined',
        'combined': True,
        'files': [
            # 2024-11-26 ip data
            'ogg2m001-ep03-20241126-0056-e91_pos.fits',
            'coj2m002-ep08-20241126-0091-e91_pos.fits',
            'coj2m002-ep08-20241126-0092-e91_pos.fits',
            'coj2m002-ep08-20241126-0093-e91_pos.fits',
            'coj2m002-ep08-20241126-0094-e91_pos.fits',
            # 2024-12-04 ip data
            'ogg2m001-ep03-20241204-0055-e91_pos.fits',
            'ogg2m001-ep03-20241204-0059-e91_pos.fits',
            'ogg2m001-ep03-20241204-0062-e91_pos.fits',
            'ogg2m001-ep03-20241204-0064-e91_pos.fits',
        ],
    },
    '2024_rp_combined_2m': {
        'date': '2024_combined',
        'filter': 'rp',
        'code': 'combined',
        'combined': True,
        'files': [
            # 2024-11-26 rp data
            'coj2m002-ep07-20241126-0096-e91_pos.fits',
            'coj2m002-ep07-20241126-0097-e91_pos.fits',
            'coj2m002-ep07-20241126-0098-e91_pos.fits',
            'coj2m002-ep07-20241126-0099-e91_pos.fits',
            # 2024-12-04 rp data
            'ogg2m001-ep02-20241204-0056-e91_pos.fits',
            'ogg2m001-ep02-20241204-0060-e91_pos.fits',
            'ogg2m001-ep02-20241204-0063-e91_pos.fits',
            'ogg2m001-ep02-20241204-0065-e91_pos.fits',
        ],
    },
    '2024_gp_combined_2m': {
        'date': '2024_combined',
        'filter': 'gp',
        'code': 'combined',
        'combined': True,
        'files': [
            # 2024-11-26 gp data
            'ogg2m001-ep04-20241126-0056-e91_pos.fits',
            'coj2m002-ep06-20241126-0091-e91_pos.fits',
            'coj2m002-ep06-20241126-0092-e91_pos.fits',
            'coj2m002-ep06-20241126-0093-e91_pos.fits',
            'coj2m002-ep06-20241126-0094-e91_pos.fits',
            # 2024-12-04 gp data
            'ogg2m001-ep04-20241204-0055-e91_pos.fits',
            'ogg2m001-ep04-20241204-0059-e91_pos.fits',
            'ogg2m001-ep04-20241204-0062-e91_pos.fits',
            'ogg2m001-ep04-20241204-0064-e91_pos.fits',
        ],
    },
    '2024_zs_combined_2m': {
        'date': '2024_combined',
        'filter': 'zs',
        'code': 'combined',
        'combined': True,
        'files': [
            # 2024-11-26 zs data
            'ogg2m001-ep05-20241126-0056-e91_pos.fits',
            'coj2m002-ep10-20241126-0092-e91_pos.fits',
            'coj2m002-ep10-20241126-0093-e91_pos.fits',
            'coj2m002-ep10-20241126-0094-e91_pos.fits',
            'coj2m002-ep10-20241126-0095-e91_pos.fits',
            # 2024-12-04 zs data
            'ogg2m001-ep05-20241204-0055-e91_pos.fits',
            'ogg2m001-ep05-20241204-0059-e91_pos.fits',
            'ogg2m001-ep05-20241204-0062-e91_pos.fits',
            'ogg2m001-ep05-20241204-0064-e91_pos.fits',
        ],
    },
}

print("=" * 80)
print("NGC 772 DATA REDUCTION - JITTER/DITHER COMBINATION WITH WCS PROJECTION")
print("=" * 80)
print(f"\nSource directory: {source_dir}")
print(f"Reduced directory: {reduced_base_dir}\n")

total_reduced = 0
total_copied = 0
header_layer = 0

def format_telescope_name(telescope_str):
    """
    Format telescope name for directory naming (replace periods with 'p').
    Examples:
      "0m4-11" or "0m4" -> "0p4m"
      "2m0" or "2.0m" or "2m0-1" -> "2m"
      "1m0" or "1.0m" or "1m0-1" -> "1m"
    """
    if telescope_str is None:
        return "unknown"
    
    tel_str = str(telescope_str).lower().replace('_', '').replace('-', '').replace('.', 'p')
    
    # Match patterns
    if '0p4' in tel_str or '0m4' in tel_str:
        return '0p4m'
    elif tel_str.startswith('2') and ('m' in tel_str or 'p' in tel_str):
        return '2m'
    elif tel_str.startswith('1') and ('m' in tel_str or 'p' in tel_str):
        return '1m'
    
    return 'unknown'

for obs_key, obs_data in sorted(files_to_reduce.items()):
    date = obs_data['date']
    filter_name = obs_data['filter']
    filter_code = obs_data['code']
    filelist = obs_data['files']
    
    print(f"\n{'='*80}")
    print(f"Processing: {date} - Filter: {filter_name} ({filter_code})")
    print(f"{'='*80}")
    
    # Read all FITS files for this observation
    hdu_list = {}
    file_info = []
    exptime_list = []  # Track individual exposure times
    telescope_name = None  # Will be extracted from FITS header
    
    # First pass: extract telescope name from first file
    for idx, filename in enumerate(filelist):
        filepath = os.path.join(source_dir, filename)
        
        if not os.path.exists(filepath):
            if idx == 0:
                print(f"  Warning: First file not found: {filename}")
            continue
        
        try:
            # Open FITS file and read data before closing
            with fits.open(filepath) as hdul:
                data = hdul[header_layer].data.copy()
                header = hdul[header_layer].header.copy()
                
                # Extract telescope name from first file
                if telescope_name is None:
                    telescope_raw = header.get('TELESCOP', 'unknown')
                    telescope_name = format_telescope_name(telescope_raw)
                    print(f"  Telescope: {telescope_raw} → {telescope_name}")
                
                # Create HDU object with copied data and header
                hdu_list[idx] = fits.PrimaryHDU(data=data, header=header)
                
                # Extract and store exposure time
                exptime = header.get('EXPTIME', None)
                if exptime is not None:
                    try:
                        exptime_list.append(float(exptime))
                    except (ValueError, TypeError):
                        pass
                
                # Store file info
                file_info.append({
                    'filename': filename,
                    'idx': idx,
                    'date': header.get('DATE-OBS', 'N/A'),
                    'exptime': header.get('EXPTIME', 'N/A'),
                    'filter': header.get('FILTER', 'N/A'),
                    'ra': header.get('RA', 'N/A'),
                    'dec': header.get('DEC', 'N/A'),
                })
        
        except Exception as e:
            print(f"  Error reading {filename}: {e}")
            continue
    
    # Now create directory with telescope name
    if telescope_name is None:
        telescope_name = 'unknown'
    
    # Create telescope_filter_date-specific subdirectory (e.g., 0p4m_ip_2021-01-23)
    filter_date_dir = f"{telescope_name}_{filter_name}_{date}"
    date_dir = os.path.join(reduced_base_dir, filter_date_dir)
    os.makedirs(date_dir, exist_ok=True)
    
    # Copy original files to output directory
    for filename in filelist:
        filepath = os.path.join(source_dir, filename)
        dst_path = os.path.join(date_dir, filename)
        
        if os.path.exists(filepath):
            if not os.path.exists(dst_path):
                shutil.copy2(filepath, dst_path)
                total_copied += 1
                print(f"  ✓ Copied: {filename}")
            else:
                print(f"  - Exists: {filename}")
    
    if len(hdu_list) == 0:
        print(f"  No valid files found for {date}")
        continue
    
    print(f"\n  Loaded {len(hdu_list)} FITS files")
    print(f"  Input files:")
    for info in sorted(file_info, key=lambda x: x['idx']):
        print(f"    {info['idx']}: {info['filename']}")
        print(f"       Date: {info['date']}, Filter: {info['filter']}, Exptime: {info['exptime']}s")
    
    # Step 1: WCS Projection to align jittered images to reference frame
    print(f"\n  Step 1: WCS Projection to reference frame...")
    reproject_list = {}
    reference_wcs = WCS(hdu_list[0].header)
    
    for i in sorted(hdu_list.keys()):
        try:
            ccd = CCDData(
                hdu_list[i].data, 
                meta=hdu_list[i].header, 
                unit=u.adu, 
                wcs=WCS(hdu_list[i].header)
            )
            reprojected_image = wcs_project(ccd, reference_wcs)
            reproject_list[i] = reprojected_image
            print(f"    ✓ Projected frame {i}: {filelist[i]}")
        except Exception as e:
            print(f"    Error projecting frame {i}: {e}")
            continue
    
    if len(reproject_list) == 0:
        print(f"  No valid projected frames for {date}")
        continue
    
    # Step 2: Sigma-clipping and average combination
    print(f"\n  Step 2: Sigma-clipping and average combination...")
    combiner = Combiner(list(reproject_list.values()))
    
    # Apply sigma-clipping to remove cosmic rays and outliers
    combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
    print(f"    Sigma-clipping applied (low=2σ, high=10σ)")
    
    # Average combine the clipped data
    final_image_sigma_clipped = combiner.average_combine()
    print(f"    ✓ Average combination (sigma-clipped) completed")
    
    # Also create median combination for comparison
    combiner_median = Combiner(list(reproject_list.values()))
    final_image_median = combiner_median.median_combine()
    print(f"    ✓ Median combination completed")
    
    # Step 3: Create output files
    # Sigma-clipped average combination
    output_filename_sigma = "stacked_image_sigma_clipped.fits"
    output_path_sigma = os.path.join(date_dir, output_filename_sigma)
    
    # Median combination
    output_filename_median = "stacked_image_median.fits"
    output_path_median = os.path.join(date_dir, output_filename_median)
    
    # Prepare header for sigma-clipped image
    hdr = hdu_list[0].header.copy()
    hdr['HISTORY'] = f'Sigma-clipped average combination from {len(reproject_list)} jittered frames.'
    hdr['HISTORY'] = f'WCS projection applied to align frames before combination.'
    hdr['HISTORY'] = f'Sigma-clipping: low_thresh=2 sigma, high_thresh=10 sigma'
    
    # Update exposure-related keywords to reflect combined exposure
    # Sum all individual exposure times from the frames
    num_combined = len(reproject_list)
    if exptime_list:
        total_exptime = sum(exptime_list)
        hdr['EXPTIME'] = total_exptime
        hdr['HISTORY'] = f'EXPTIME is sum of all {len(exptime_list)} frames: {total_exptime}s'
        print(f"    Total EXPTIME (sum): {total_exptime}s from {len(exptime_list)} frames")
    
    hdr['NCOMBINE'] = num_combined
    hdr['REDUCEDAT'] = 'NGC772'
    hdr['REDFILT'] = (filter_name, 'Filter name from FITS header')
    hdr['REDFCOD'] = (filter_code, 'Filter code from filename')
    
    # Write sigma-clipped image
    data_to_write_sigma = final_image_sigma_clipped.data.filled(np.nan) if np.ma.isMaskedArray(final_image_sigma_clipped.data) else final_image_sigma_clipped.data
    fits.PrimaryHDU(data=data_to_write_sigma, header=hdr).writeto(output_path_sigma, overwrite=True)
    total_reduced += 1
    
    # Prepare header for median image
    hdr_median = hdu_list[0].header.copy()
    hdr_median['HISTORY'] = f'Median combination from {len(reproject_list)} jittered frames.'
    hdr_median['HISTORY'] = f'WCS projection applied to align frames before combination.'
    
    # Update exposure-related keywords to reflect combined exposure
    # Sum all individual exposure times from the frames
    if exptime_list:
        total_exptime = sum(exptime_list)
        hdr_median['EXPTIME'] = total_exptime
        hdr_median['HISTORY'] = f'EXPTIME is sum of all {len(exptime_list)} frames: {total_exptime}s'
    
    hdr_median['NCOMBINE'] = num_combined
    hdr_median['REDUCEDAT'] = 'NGC772'
    hdr_median['REDFILT'] = (filter_name, 'Filter name from FITS header')
    hdr_median['REDFCOD'] = (filter_code, 'Filter code from filename')
    
    # Write median image
    data_to_write_median = final_image_median.data.filled(np.nan) if np.ma.isMaskedArray(final_image_median.data) else final_image_median.data
    fits.PrimaryHDU(data=data_to_write_median, header=hdr_median).writeto(output_path_median, overwrite=True)
    total_reduced += 1
    
    print(f"\n  Step 3: Output files created")
    print(f"    ✓ {output_filename_sigma}")
    print(f"      Shape: {final_image_sigma_clipped.data.shape}, Combined from {num_combined} frames")
    print(f"    ✓ {output_filename_median}")
    print(f"      Shape: {final_image_median.data.shape}, Combined from {num_combined} frames")

print(f"\n{'='*80}")
print(f"REDUCTION COMPLETE!")
print(f"{'='*80}")
print(f"  Total files copied: {total_copied}")
print(f"  Total reduced images created: {total_reduced}")
print(f"  Output directory: {reduced_base_dir}")
print(f"{'='*80}\n")
