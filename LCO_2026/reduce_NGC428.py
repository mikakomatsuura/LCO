#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce NGC 428 FITS data files.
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
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC428/all_data/'
reduced_base_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC428/reduced/'

# Create reduced data directory
os.makedirs(reduced_base_dir, exist_ok=True)

# NGC 428 observations with actual available files

files_to_reduce = {
    '2018-02-25_w_kb80': {
        'date': '2018-02-25',
        'filter': 'w',
        'code': 'kb80',
        'files': [
            'elp0m411-kb80-20180225-0068-e91.fits.fz',
        ],
    },
    '2026-12-11_B_fa19': {
        'date': '2026-12-11',
        'filter': 'B',
        'code': 'fa19',
        'files': [
            'coj1m003-fa19-20261211-0080-e91.fits.fz',
            'coj1m003-fa19-20261211-0082-e91.fits.fz',
            'coj1m003-fa19-20261211-0084-e91.fits.fz',
            'coj1m003-fa19-20261211-0086-e91.fits.fz',
            'coj1m003-fa19-20261211-0088-e91.fits.fz',
            'coj1m003-fa19-20261211-0090-e91.fits.fz',
            'coj1m003-fa19-20261211-0092-e91.fits.fz',
            'coj1m003-fa19-20261211-0094-e91.fits.fz',
            'coj1m003-fa19-20261211-0096-e91.fits.fz',
        ],
    },
    '2026-12-11_R_fa19': {
        'date': '2026-12-11',
        'filter': 'R',
        'code': 'fa19',
        'files': [
            'coj1m003-fa19-20261211-0081-e91.fits.fz',
            'coj1m003-fa19-20261211-0083-e91.fits.fz',
            'coj1m003-fa19-20261211-0085-e91.fits.fz',
            'coj1m003-fa19-20261211-0087-e91.fits.fz',
            'coj1m003-fa19-20261211-0089-e91.fits.fz',
            'coj1m003-fa19-20261211-0091-e91.fits.fz',
            'coj1m003-fa19-20261211-0093-e91.fits.fz',
            'coj1m003-fa19-20261211-0095-e91.fits.fz',
            'coj1m003-fa19-20261211-0097-e91.fits.fz',
        ],
    },
    '2026-09-02_gp_ep04': {
        'date': '2026-09-02',
        'filter': 'gp',
        'code': 'ep04',
        'files': [
            'ogg2m001-ep04-20260902-0160-e91.fits.fz',
        ],
    },
    '2026-09-02_ip_ep03': {
        'date': '2026-09-02',
        'filter': 'ip',
        'code': 'ep03',
        'files': [
            'ogg2m001-ep03-20260902-0171-e91.fits.fz',
        ],
    },
    '2026-09-02_rp_ep02': {
        'date': '2026-09-02',
        'filter': 'rp',
        'code': 'ep02',
        'files': [
            'ogg2m001-ep02-20260902-0160-e91.fits.fz',
        ],
    },
}

print("=" * 80)
print("NGC 428 DATA REDUCTION - JITTER/DITHER COMBINATION WITH WCS PROJECTION")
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
    
    # Create telescope_filter_date-specific subdirectory (e.g., 1m_B_2026-12-11)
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
    
    # For single-file datasets, skip reduction
    if len(hdu_list) == 1:
        print(f"  Single file dataset - no combination needed")
        continue
    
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
    print(f"    Sigma-clipping applied (low=2 sigma, high=10 sigma)")
    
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
    hdr['REDUCEDAT'] = 'NGC428'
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
    hdr_median['REDUCEDAT'] = 'NGC428'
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
print(f"NGC 428 REDUCTION COMPLETE!")
print(f"{'='*80}")
print(f"  Total files copied: {total_copied}")
print(f"  Total reduced images created: {total_reduced}")
print(f"  Output directory: {reduced_base_dir}")
print(f"{'='*80}\n")
