#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce V-band Palomar 1 FITS data files with individual WCS reprojection.
Reprojects each file individually to master WCS, saves reprojected files,
then applies sigma-clipping and combination.
This provides better memory management and quality control.
"""

from ccdproc import CCDData, wcs_project, Combiner
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
import numpy as np
import os
import shutil

# Paths
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/Palomar1/all_data/'
reduced_base_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/Palomar1/reduced/'

# Create reduced data directory
os.makedirs(reduced_base_dir, exist_ok=True)

# V-band only: 2026-12-09 (large dataset requiring individual file reprojection)
# V-band files have ODD sequence numbers: 0163, 0165, 0167, ... 0197
files_to_reduce = {
    '2026-12-09_V_sq31': {
        'date': '2026-12-09',
        'filter': 'V',
        'code': 'sq31',
        'files': [
            'elp0m414-sq31-20261209-0163-e91.fits.fz',
            'elp0m414-sq31-20261209-0165-e91.fits.fz',
            'elp0m414-sq31-20261209-0167-e91.fits.fz',
            'elp0m414-sq31-20261209-0169-e91.fits.fz',
            'elp0m414-sq31-20261209-0171-e91.fits.fz',
            'elp0m414-sq31-20261209-0173-e91.fits.fz',
            'elp0m414-sq31-20261209-0175-e91.fits.fz',
            'elp0m414-sq31-20261209-0177-e91.fits.fz',
            'elp0m414-sq31-20261209-0179-e91.fits.fz',
            'elp0m414-sq31-20261209-0181-e91.fits.fz',
            'elp0m414-sq31-20261209-0183-e91.fits.fz',
            'elp0m414-sq31-20261209-0185-e91.fits.fz',
            'elp0m414-sq31-20261209-0187-e91.fits.fz',
            'elp0m414-sq31-20261209-0189-e91.fits.fz',
            'elp0m414-sq31-20261209-0191-e91.fits.fz',
            'elp0m414-sq31-20261209-0193-e91.fits.fz',
            'elp0m414-sq31-20261209-0195-e91.fits.fz',
            'elp0m414-sq31-20261209-0197-e91.fits.fz',
        ],
    },
}

print("=" * 80)
print("PALOMAR 1 V-BAND DATA REDUCTION - INDIVIDUAL FILE REPROJECTION")
print("=" * 80)
print(f"\nSource directory: {source_dir}")
print(f"Reduced directory: {reduced_base_dir}\n")

total_reduced = 0
total_copied = 0
header_layer = 1

def format_telescope_name(telescope_str):
    """Format telescope name for directory naming."""
    if telescope_str is None:
        return "unknown"
    
    tel_str = str(telescope_str).lower().replace('_', '').replace('-', '').replace('.', 'p')
    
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
    
    # For single-file datasets, just copy and move on
    if len(filelist) == 1:
        print(f"  Single file dataset - copying only")
        filepath = os.path.join(source_dir, filelist[0])
        
        if os.path.exists(filepath):
            with fits.open(filepath) as hdul:
                telescope_raw = hdul[header_layer].header.get('TELESCOP', 'unknown')
                telescope_name = format_telescope_name(telescope_raw)
            
            filter_date_dir = f"{telescope_name}_{filter_name}_{date}"
            date_dir = os.path.join(reduced_base_dir, filter_date_dir)
            os.makedirs(date_dir, exist_ok=True)
            
            dst_path = os.path.join(date_dir, filelist[0])
            if not os.path.exists(dst_path):
                shutil.copy2(filepath, dst_path)
                total_copied += 1
                print(f"  ✓ Copied: {filelist[0]}")
        continue
    
    # For multi-file datasets, reproject each file individually
    print(f"  Total files: {len(filelist)}")
    print(f"  Step 1: Reading all files and defining master WCS...\n")
    
    # Read first file to define master WCS
    master_wcs = None
    all_headers = []
    telescope_name = None
    
    for idx, filename in enumerate(filelist):
        filepath = os.path.join(source_dir, filename)
        
        if not os.path.exists(filepath):
            if idx == 0:
                print(f"  Warning: First file not found: {filename}")
            continue
        
        try:
            with fits.open(filepath) as hdul:
                header = hdul[header_layer].header.copy()
                all_headers.append(header)
                
                if master_wcs is None:
                    master_wcs = WCS(header)
                    telescope_raw = header.get('TELESCOP', 'unknown')
                    telescope_name = format_telescope_name(telescope_raw)
                    print(f"  Master WCS defined from first file")
                    print(f"  Telescope: {telescope_raw} → {telescope_name}\n")
        except Exception as e:
            print(f"  Error reading header of {filename}: {e}")
            continue
    
    if telescope_name is None:
        telescope_name = 'unknown'
    
    if master_wcs is None:
        print(f"  Failed to define master WCS")
        continue
    
    # Create output directory
    filter_date_dir = f"{telescope_name}_{filter_name}_{date}"
    date_dir = os.path.join(reduced_base_dir, filter_date_dir)
    os.makedirs(date_dir, exist_ok=True)
    
    # Create subdirectory for reprojected individual files
    reproj_dir = os.path.join(date_dir, 'reprojected_individual')
    os.makedirs(reproj_dir, exist_ok=True)
    
    # Copy original files to output directory
    for filename in filelist:
        filepath = os.path.join(source_dir, filename)
        dst_path = os.path.join(date_dir, filename)
        
        if os.path.exists(filepath):
            if not os.path.exists(dst_path):
                shutil.copy2(filepath, dst_path)
                total_copied += 1
    
    # Step 2: Reproject each file individually to master WCS and save
    print(f"  Step 2: Reprojecting each file to master WCS...")
    reproj_files = []
    
    for idx, filename in enumerate(filelist):
        filepath = os.path.join(source_dir, filename)
        
        if not os.path.exists(filepath):
            continue
        
        try:
            with fits.open(filepath) as hdul:
                data = hdul[header_layer].data.copy()
                header = hdul[header_layer].header.copy()
                
                # Create CCDData object with original WCS
                ccd = CCDData(
                    data,
                    meta=header,
                    unit=u.adu,
                    wcs=WCS(header)
                )
                
                # Reproject to master WCS
                reprojected = wcs_project(ccd, master_wcs)
                
                # Save reprojected file
                reproj_filename = filename.replace('.fits', '_reproj.fits').replace('.fz', '')
                reproj_filepath = os.path.join(reproj_dir, reproj_filename)
                
                # Create FITS HDU with reprojected WCS
                hdu_reproj = fits.PrimaryHDU(
                    data=reprojected.data,
                    header=reprojected.wcs.to_header()
                )
                
                # Add processing metadata
                hdu_reproj.header['HISTORY'] = f'Reprojected to master WCS from {filename}'
                hdu_reproj.writeto(reproj_filepath, overwrite=True)
                
                reproj_files.append(reproj_filepath)
                print(f"    ✓ {idx+1:2d}/{len(filelist)}: {filename} → {reproj_filename}")
        
        except Exception as e:
            print(f"    Error processing {filename}: {e}")
            continue
    
    if len(reproj_files) == 0:
        print(f"  No files were successfully reprojected")
        continue
    
    print(f"\n  Step 3: Reading reprojected files and applying sigma-clipping + combination...\n")
    
    # Step 3: Read reprojected files
    reproj_data_list = []
    
    for reproj_filepath in reproj_files:
        try:
            with fits.open(reproj_filepath) as hdul:
                data = hdul[0].data.copy()
                header = hdul[0].header.copy()
                reproj_data_list.append((data, header))
                print(f"    ✓ Read: {os.path.basename(reproj_filepath)}")
        except Exception as e:
            print(f"    Error reading {reproj_filepath}: {e}")
            continue
    
    if len(reproj_data_list) == 0:
        print(f"  No reprojected files could be read")
        continue
    
    # Step 4: Create CCDData objects from reprojected data
    print(f"\n  Step 4: Sigma-clipping and combination...")
    
    ccd_list = []
    for data, header in reproj_data_list:
        ccd = CCDData(
            data,
            meta=header,
            unit=u.adu,
            wcs=WCS(header)
        )
        ccd_list.append(ccd)
    
    # Step 5: Sigma-clipping and combination
    combiner_sigma = Combiner(ccd_list)
    combiner_sigma.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
    final_image_sigma_clipped = combiner_sigma.average_combine()
    
    combiner_median = Combiner(ccd_list)
    final_image_median = combiner_median.median_combine()
    
    print(f"  ✓ Combined {len(reproj_data_list)} files using sigma-clipping")
    
    # Step 6: Save final combined images
    print(f"\n  Step 5: Saving final combined images...\n")
    
    hdr_final = all_headers[0].copy()
    hdr_final['HISTORY'] = f'Hierarchical reduction: {len(reproj_data_list)} frames'
    hdr_final['HISTORY'] = f'Each file: WCS projection to master frame'
    hdr_final['HISTORY'] = f'Final: Average of WCS-projected + sigma-clipped (2-10 sigma) frames'
    
    # Sigma-clipped average
    hdu_sigma = fits.PrimaryHDU(
        data=final_image_sigma_clipped.data,
        header=final_image_sigma_clipped.wcs.to_header()
    )
    for key, val in hdr_final.items():
        if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
            if key not in hdu_sigma.header:
                hdu_sigma.header[key] = val
    
    hdu_sigma.writeto(os.path.join(date_dir, f'stacked_image_sigma_clipped.fits'), overwrite=True)
    total_reduced += 1
    print(f"  ✓ Saved: stacked_image_sigma_clipped.fits")
    
    # Median combination
    hdu_median = fits.PrimaryHDU(
        data=final_image_median.data,
        header=final_image_median.wcs.to_header()
    )
    for key, val in hdr_final.items():
        if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
            if key not in hdu_median.header:
                hdu_median.header[key] = val
    
    hdu_median.writeto(os.path.join(date_dir, f'stacked_image_median.fits'), overwrite=True)
    total_reduced += 1
    print(f"  ✓ Saved: stacked_image_median.fits")

print(f"\n{'='*80}")
print("REDUCTION COMPLETE!")
print(f"{'='*80}")
print(f"  Total files copied: {total_copied}")
print(f"  Total reduced images created: {total_reduced}")
print(f"  Output directory: {reduced_base_dir}")
print(f"{'='*80}\n")
