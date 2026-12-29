#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce selected NGC 253 FITS data files.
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
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC253/all_data/'
reduced_base_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC253/reduced/'

# Create reduced data directory
os.makedirs(reduced_base_dir, exist_ok=True)

# Files to reduce (from DETAILED_INDEX.txt - NGC 253):
# NGC253 observations to be reduced:
# - 2024-06-11: 8 file(s) [0.4m[sq34]] - B filter - Exposure: 8.0m
# - 2024-07-30: 101 file(s) [0.4m[sq39](27f) + 0.4m[sq39](26f) + 0.4m[sq40](24f) + 0.4m[sq40](24f)] - B filter - Exposure: 50.5m
# - 2016-08-21: 5 file(s) [1.0m[fl04]] - R filter - Exposure: 5.6m
# - 2024-07-29: 13 file(s) [0.4m[sq37](6f) + 0.4m[sq37](7f)] - V filter - Exposure: 28.5m
# - 2026-01-21: 15 files each from ep06 (gp), ep08 (ip), and ep07 (rp) - Exposure: 21.5m each

files_to_reduce = {
    '2024-06-11_B_sq34': {
        'date': '2024-06-11',
        'filter': 'B',
        'code': 'sq34',
        'files': [
            'lsc0m476-sq34-20240611-0271-e91.fits.fz',
            'lsc0m476-sq34-20240611-0272-e91.fits.fz',
            'lsc0m476-sq34-20240611-0273-e91.fits.fz',
            'lsc0m476-sq34-20240611-0274-e91.fits.fz',
        ],
    },
    '2024-07-30_B_sq39_sq40': {
        'date': '2024-07-30',
        'filter': 'B',
        'code': 'sq39/sq40',
        'files': [
            # Deferred 2024-07-30 filenames, retained for later:
            # 'cpt0m439-sq39-20240730-0389-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0392-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0395-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0398-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0401-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0404-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0407-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0410-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0413-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0416-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0419-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0422-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0425-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0428-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0431-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0434-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0437-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0440-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0443-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0446-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0449-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0452-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0455-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0458-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0461-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0464-e91.fits.fz',
            # 'cpt0m439-sq39-20240730-0467-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0127-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0130-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0133-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0136-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0139-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0142-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0145-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0148-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0151-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0154-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0157-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0160-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0163-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0166-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0169-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0172-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0175-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0178-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0181-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0184-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0187-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0190-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0193-e91.fits.fz',
            # 'ogg0m463-sq40-20240730-0196-e91.fits.fz',
        ],
    },
    '2016-08-21_R_fl04': {
        'date': '2016-08-21',
        'filter': 'R',
        'code': 'fl04',
        'files': [
            'lsc1m004-fl04-20160821-0204-e91.fits.fz',
            'lsc1m004-fl04-20160821-0205-e91.fits.fz',
            'lsc1m004-fl04-20160821-0206-e91.fits.fz',
            'lsc1m004-fl04-20160821-0207-e91.fits.fz',
            'lsc1m004-fl04-20160821-0208-e91.fits.fz',
        ],
    },
    '2024-07-29_V_sq37': {
        'date': '2024-07-29',
        'filter': 'V',
        'code': 'sq37',
        'files': [
            'coj0m421-sq37-20240729-0399-e91.fits.fz',
            'coj0m421-sq37-20240729-0400-e91.fits.fz',
            'coj0m421-sq37-20240729-0401-e91.fits.fz',
            'coj0m421-sq37-20240729-0402-e91.fits.fz',
            'coj0m421-sq37-20240729-0411-e91.fits.fz',
            'coj0m421-sq37-20240729-0412-e91.fits.fz',
        ],
    },
    '2026-01-21_gp_ep06': {
        'date': '2026-01-21',
        'filter': 'gp',
        'code': 'ep06',
        'files': [
            'coj2m002-ep06-20260121-0057-e91.fits.fz',
            'coj2m002-ep06-20260121-0058-e91.fits.fz',
            'coj2m002-ep06-20260121-0059-e91.fits.fz',
            'coj2m002-ep06-20260121-0060-e91.fits.fz',
            'coj2m002-ep06-20260121-0061-e91.fits.fz',
            'coj2m002-ep06-20260121-0062-e91.fits.fz',
            'coj2m002-ep06-20260121-0063-e91.fits.fz',
            'coj2m002-ep06-20260121-0064-e91.fits.fz',
            'coj2m002-ep06-20260121-0065-e91.fits.fz',
            'coj2m002-ep06-20260121-0066-e91.fits.fz',
            'coj2m002-ep06-20260121-0067-e91.fits.fz',
            'coj2m002-ep06-20260121-0068-e91.fits.fz',
            'coj2m002-ep06-20260121-0069-e91.fits.fz',
            'coj2m002-ep06-20260121-0070-e91.fits.fz',
            'coj2m002-ep06-20260121-0071-e91.fits.fz',
        ],
    },
    '2026-01-21_ip_ep08': {
        'date': '2026-01-21',
        'filter': 'ip',
        'code': 'ep08',
        'files': [
            'coj2m002-ep08-20260121-0057-e91.fits.fz',
            'coj2m002-ep08-20260121-0058-e91.fits.fz',
            'coj2m002-ep08-20260121-0059-e91.fits.fz',
            'coj2m002-ep08-20260121-0060-e91.fits.fz',
            'coj2m002-ep08-20260121-0061-e91.fits.fz',
            'coj2m002-ep08-20260121-0062-e91.fits.fz',
            'coj2m002-ep08-20260121-0063-e91.fits.fz',
            'coj2m002-ep08-20260121-0064-e91.fits.fz',
            'coj2m002-ep08-20260121-0065-e91.fits.fz',
            'coj2m002-ep08-20260121-0066-e91.fits.fz',
            'coj2m002-ep08-20260121-0067-e91.fits.fz',
            'coj2m002-ep08-20260121-0068-e91.fits.fz',
            'coj2m002-ep08-20260121-0069-e91.fits.fz',
            'coj2m002-ep08-20260121-0070-e91.fits.fz',
            'coj2m002-ep08-20260121-0071-e91.fits.fz',
        ],
    },
    '2026-01-21_rp_ep07': {
        'date': '2026-01-21',
        'filter': 'rp',
        'code': 'ep07',
        'files': [
            'coj2m002-ep07-20260121-0058-e91.fits.fz',
            'coj2m002-ep07-20260121-0059-e91.fits.fz',
            'coj2m002-ep07-20260121-0060-e91.fits.fz',
            'coj2m002-ep07-20260121-0061-e91.fits.fz',
            'coj2m002-ep07-20260121-0062-e91.fits.fz',
            'coj2m002-ep07-20260121-0063-e91.fits.fz',
            'coj2m002-ep07-20260121-0064-e91.fits.fz',
            'coj2m002-ep07-20260121-0065-e91.fits.fz',
            'coj2m002-ep07-20260121-0066-e91.fits.fz',
            'coj2m002-ep07-20260121-0067-e91.fits.fz',
            'coj2m002-ep07-20260121-0068-e91.fits.fz',
            'coj2m002-ep07-20260121-0069-e91.fits.fz',
            'coj2m002-ep07-20260121-0070-e91.fits.fz',
            'coj2m002-ep07-20260121-0071-e91.fits.fz',
            'coj2m002-ep07-20260121-0072-e91.fits.fz',
        ],
    },
}

print("=" * 80)
print("NGC 253 DATA REDUCTION - JITTER/DITHER COMBINATION WITH WCS PROJECTION")
print("=" * 80)
print(f"\nSource directory: {source_dir}")
print(f"Reduced directory: {reduced_base_dir}\n")

total_reduced = 0
total_copied = 0
header_layer = 1  # Science data is in HDU 1 (SCI extension), not HDU 0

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
    hdr['REDUCEDAT'] = 'NGC253'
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
    hdr_median['REDUCEDAT'] = 'NGC253'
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
