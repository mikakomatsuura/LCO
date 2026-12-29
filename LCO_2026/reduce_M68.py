#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce selected M68 FITS data files.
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
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/M68/all_data/'
reduced_base_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/M68/reduced/'

# Create reduced data directory
os.makedirs(reduced_base_dir, exist_ok=True)

# M68 observations with actual available files

files_to_reduce = {
    '2022-08-08_B_kb23': {
        'date': '2022-08-08',
        'filter': 'B',
        'code': 'kb23',
        'files': [
            'coj0m403-kb23-20220808-0042-e91.fits.fz',
        ],
    },
    '2024-01-06_ip_fa01': {
        'date': '2024-01-06',
        'filter': 'ip',
        'code': 'fa01',
        'files': [
            'cpt1m013-fa01-20240106-0252-e91.fits.fz',
            'cpt1m013-fa01-20240106-0253-e91.fits.fz',
            'cpt1m013-fa01-20240106-0254-e91.fits.fz',
            'cpt1m013-fa01-20240106-0255-e91.fits.fz',
            'cpt1m013-fa01-20240106-0256-e91.fits.fz',
            'cpt1m013-fa01-20240106-0257-e91.fits.fz',
        ],
    },
    '2024-02-08_V_sq38': {
        'date': '2024-02-08',
        'filter': 'V',
        'code': 'sq38',
        'files': [
            'cpt0m439-sq38-20240208-0190-e91.fits.fz',
            'cpt0m439-sq38-20240208-0191-e91.fits.fz',
            'cpt0m439-sq38-20240208-0192-e91.fits.fz',
            'cpt0m439-sq38-20240208-0193-e91.fits.fz',
            'cpt0m439-sq38-20240208-0194-e91.fits.fz',
            'cpt0m439-sq38-20240208-0195-e91.fits.fz',
            'cpt0m439-sq38-20240208-0196-e91.fits.fz',
        ],
    },
    '2024-02-08_ip_sq38': {
        'date': '2024-02-08',
        'filter': 'ip',
        'code': 'sq38',
        'files': [
            'cpt0m439-sq38-20240208-0197-e91.fits.fz',
            'cpt0m439-sq38-20240208-0198-e91.fits.fz',
            'cpt0m439-sq38-20240208-0199-e91.fits.fz',
            'cpt0m439-sq38-20240208-0200-e91.fits.fz',
        ],
    },

    '2021-02-11_ep02': {
        'date': '2021-02-11',
        'filter': 'ep02',
        'code': 'ep02',
        'files': [
            'ogg2m001-ep02-20210211-0658-e91.fits.fz',
        ],
    },
    '2021-02-11_ep03': {
        'date': '2021-02-11',
        'filter': 'ep03',
        'code': 'ep03',
        'files': [
            'ogg2m001-ep03-20210211-0892-e91.fits.fz',
        ],
    },
    '2021-02-11_ep04': {
        'date': '2021-02-11',
        'filter': 'ep04',
        'code': 'ep04',
        'files': [
            'ogg2m001-ep04-20210211-0257-e91.fits.fz',
        ],
    },
    '2024-04-12_ep06': {
        'date': '2024-04-12',
        'filter': 'ep06',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20240412-0063-e91.fits.fz',
        ],
    },
    '2024-04-12_ep07': {
        'date': '2024-04-12',
        'filter': 'ep07',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20240412-0064-e91.fits.fz',
        ],
    },
    '2024-04-12_ep08': {
        'date': '2024-04-12',
        'filter': 'ep08',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20240412-0063-e91.fits.fz',
        ],
    },
    '2025-05-23_ep06': {
        'date': '2025-05-23',
        'filter': 'ep06',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20250523-0060-e91.fits.fz',
        ],
    },
    '2025-05-23_ep07': {
        'date': '2025-05-23',
        'filter': 'ep07',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20250523-0061-e91.fits.fz',
        ],
    },
    '2025-05-23_ep08': {
        'date': '2025-05-23',
        'filter': 'ep08',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20250523-0060-e91.fits.fz',
        ],
    },
    '2025-06-19_ep06': {
        'date': '2025-06-19',
        'filter': 'ep06',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20250619-0057-e91.fits.fz',
        ],
    },
    '2025-06-19_ep07': {
        'date': '2025-06-19',
        'filter': 'ep07',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20250619-0059-e91.fits.fz',
        ],
    },
    '2025-06-19_ep08': {
        'date': '2025-06-19',
        'filter': 'ep08',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20250619-0057-e91.fits.fz',
        ],
    },
    '2026-08-03_ep06': {
        'date': '2026-08-03',
        'filter': 'ep06',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20260803-0058-e91.fits.fz',
        ],
    },
    '2026-08-03_ep07': {
        'date': '2026-08-03',
        'filter': 'ep07',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20260803-0060-e91.fits.fz',
        ],
    },
    '2026-08-03_ep08': {
        'date': '2026-08-03',
        'filter': 'ep08',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20260803-0058-e91.fits.fz',
        ],
    },
}

print("=" * 80)
print("M68 DATA REDUCTION - JITTER/DITHER COMBINATION WITH WCS PROJECTION")
print("=" * 80)
print(f"\nSource directory: {source_dir}")
print(f"Reduced directory: {reduced_base_dir}\n")

total_reduced = 0
total_copied = 0
header_layer = 1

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
    num_combined = len(reproject_list)
    for key in ['EXPTIME', 'EXP_TIME', 'EXPOSURE', 'ITIME']:
        if key in hdr:
            try:
                original_exptime = float(hdr[key])
                hdr[key] = original_exptime * num_combined
                hdr['HISTORY'] = f'{key} scaled by {num_combined}x for combined exposure.'
            except Exception:
                pass
    
    hdr['NCOMBINE'] = num_combined
    hdr['REDUCEDAT'] = 'M68'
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
    
    for key in ['EXPTIME', 'EXP_TIME', 'EXPOSURE', 'ITIME']:
        if key in hdr_median:
            try:
                original_exptime = float(hdr_median[key])
                hdr_median[key] = original_exptime * num_combined
                hdr_median['HISTORY'] = f'{key} scaled by {num_combined}x for combined exposure.'
            except Exception:
                pass
    
    hdr_median['NCOMBINE'] = num_combined
    hdr_median['REDUCEDAT'] = 'M68'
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
