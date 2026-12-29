#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reduce V-band Palomar 1 FITS data files with hierarchical grouping.
Splits large datasets into groups, performs sigma-clipping and combination
on each group separately, then averages the final results.
This reduces memory usage significantly.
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

# V-band only: 2026-12-09 (large dataset requiring hierarchical processing)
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
print("PALOMAR 1 V-BAND DATA REDUCTION - HIERARCHICAL GROUPING WITH MEMORY OPTIMIZATION")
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

def process_group(group_hdu_list, group_num, filelist, date_dir, hdr_template, num_combined_total, filter_name, filter_code):
    """
    Process a single group of files: WCS projection, sigma-clipping, and combination.
    Returns the final combined image and header.
    """
    print(f"\n    Group {group_num}:")
    
    # Step 1: WCS Projection
    print(f"      Step 1: WCS Projection to reference frame...")
    reproject_list = {}
    
    # Get the first key in the group (may not be 0)
    first_key = sorted(group_hdu_list.keys())[0]
    reference_wcs = WCS(group_hdu_list[first_key].header)
    
    for i in sorted(group_hdu_list.keys()):
        try:
            ccd = CCDData(
                group_hdu_list[i].data, 
                meta=group_hdu_list[i].header, 
                unit=u.adu, 
                wcs=WCS(group_hdu_list[i].header)
            )
            reprojected_image = wcs_project(ccd, reference_wcs)
            reproject_list[i] = reprojected_image
        except Exception as e:
            print(f"        Error projecting frame {i}: {e}")
            continue
    
    if len(reproject_list) == 0:
        print(f"      No valid projected frames for group {group_num}")
        return None, None
    
    # Step 2: Sigma-clipping and combination
    print(f"      Step 2: Sigma-clipping and combination...")
    combiner = Combiner(list(reproject_list.values()))
    combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
    
    # Create both sigma-clipped average and median
    final_image_sigma_clipped = combiner.average_combine()
    
    combiner_median = Combiner(list(reproject_list.values()))
    final_image_median = combiner_median.median_combine()
    
    print(f"      ✓ Group {group_num}: {len(reproject_list)} frames combined")
    
    # Store the group's reference WCS for later master WCS reprojection
    final_image_sigma_clipped.wcs = reference_wcs
    final_image_median.wcs = reference_wcs
    
    return final_image_sigma_clipped, final_image_median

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
    
    # For multi-file datasets, split into groups
    print(f"  Total files: {len(filelist)}")
    print(f"  Splitting into groups for memory optimization...\n")
    
    # Read all FITS files and store metadata
    all_hdu_list = {}
    file_info = []
    telescope_name = None
    
    for idx, filename in enumerate(filelist):
        filepath = os.path.join(source_dir, filename)
        
        if not os.path.exists(filepath):
            if idx == 0:
                print(f"  Warning: First file not found: {filename}")
            continue
        
        try:
            with fits.open(filepath) as hdul:
                data = hdul[header_layer].data.copy()
                header = hdul[header_layer].header.copy()
                
                if telescope_name is None:
                    telescope_raw = header.get('TELESCOP', 'unknown')
                    telescope_name = format_telescope_name(telescope_raw)
                    print(f"  Telescope: {telescope_raw} → {telescope_name}")
                
                all_hdu_list[idx] = fits.PrimaryHDU(data=data, header=header)
                
                file_info.append({
                    'filename': filename,
                    'idx': idx,
                    'date': header.get('DATE-OBS', 'N/A'),
                    'exptime': header.get('EXPTIME', 'N/A'),
                    'filter': header.get('FILTER', 'N/A'),
                })
        except Exception as e:
            print(f"  Error reading {filename}: {e}")
            continue
    
    if telescope_name is None:
        telescope_name = 'unknown'
    
    # Create output directory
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
    
    if len(all_hdu_list) == 0:
        print(f"  No valid files found for {date}")
        continue
    
    # Split into three groups
    sorted_indices = sorted(all_hdu_list.keys())
    group_size = len(sorted_indices) // 3
    
    group1_indices = sorted_indices[:group_size]
    group2_indices = sorted_indices[group_size:2*group_size]
    group3_indices = sorted_indices[2*group_size:]
    
    group1_hdu = {idx: all_hdu_list[idx] for idx in group1_indices}
    group2_hdu = {idx: all_hdu_list[idx] for idx in group2_indices}
    group3_hdu = {idx: all_hdu_list[idx] for idx in group3_indices}
    
    print(f"  Group 1: {len(group1_hdu)} files")
    print(f"  Group 2: {len(group2_hdu)} files")
    print(f"  Group 3: {len(group3_hdu)} files")
    
    # Define master WCS from first file of all data
    master_wcs = WCS(all_hdu_list[sorted(all_hdu_list.keys())[0]].header)
    print(f"\n  Master WCS defined from first file")
    
    # Process each group separately and save intermediate results
    group1_sigma, group1_median = process_group(group1_hdu, 1, filelist, date_dir, all_hdu_list[0].header, len(all_hdu_list), filter_name, filter_code)
    
    if group1_sigma is not None and group1_median is not None:
        # Reproject group results to master WCS
        print(f"  Reprojecting Group 1 to master WCS...")
        group1_sigma_reproj = wcs_project(group1_sigma, master_wcs)
        group1_median_reproj = wcs_project(group1_median, master_wcs)
        
        # Save Group 1 results
        hdr_g1 = all_hdu_list[0].header.copy()
        hdr_g1['HISTORY'] = f'Group 1 of 3: WCS projection + sigma-clipping (2-10 sigma) + combination ({len(group1_hdu)} files)'
        hdr_g1['HISTORY'] = f'Reprojected to master WCS from first file'
        hdu_g1_sigma = fits.PrimaryHDU(data=group1_sigma_reproj.data, header=group1_sigma_reproj.wcs.to_header())
        # Merge headers - keep WCS from reprojected image, add processing history
        for key, val in hdr_g1.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g1_sigma.header:
                    hdu_g1_sigma.header[key] = val
        hdu_g1_sigma.writeto(os.path.join(date_dir, f'group1_stacked_image_sigma_clipped.fits'), overwrite=True)
        
        hdu_g1_median = fits.PrimaryHDU(data=group1_median_reproj.data, header=group1_median_reproj.wcs.to_header())
        for key, val in hdr_g1.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g1_median.header:
                    hdu_g1_median.header[key] = val
        hdu_g1_median.writeto(os.path.join(date_dir, f'group1_stacked_image_median.fits'), overwrite=True)
        print(f"  ✓ Saved Group 1 (reprojected to master WCS)")
        
        # Update group variables with reprojected versions for final combination
        group1_sigma = group1_sigma_reproj
        group1_median = group1_median_reproj
    
    # Clear group 1 from memory
    del group1_hdu
    
    group2_sigma, group2_median = process_group(group2_hdu, 2, filelist, date_dir, all_hdu_list[0].header, len(all_hdu_list), filter_name, filter_code)
    
    if group2_sigma is not None and group2_median is not None:
        # Reproject group results to master WCS
        print(f"  Reprojecting Group 2 to master WCS...")
        group2_sigma_reproj = wcs_project(group2_sigma, master_wcs)
        group2_median_reproj = wcs_project(group2_median, master_wcs)
        
        # Save Group 2 results
        hdr_g2 = all_hdu_list[0].header.copy()
        hdr_g2['HISTORY'] = f'Group 2 of 3: WCS projection + sigma-clipping (2-10 sigma) + combination ({len(group2_hdu)} files)'
        hdr_g2['HISTORY'] = f'Reprojected to master WCS from first file'
        hdu_g2_sigma = fits.PrimaryHDU(data=group2_sigma_reproj.data, header=group2_sigma_reproj.wcs.to_header())
        for key, val in hdr_g2.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g2_sigma.header:
                    hdu_g2_sigma.header[key] = val
        hdu_g2_sigma.writeto(os.path.join(date_dir, f'group2_stacked_image_sigma_clipped.fits'), overwrite=True)
        
        hdu_g2_median = fits.PrimaryHDU(data=group2_median_reproj.data, header=group2_median_reproj.wcs.to_header())
        for key, val in hdr_g2.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g2_median.header:
                    hdu_g2_median.header[key] = val
        hdu_g2_median.writeto(os.path.join(date_dir, f'group2_stacked_image_median.fits'), overwrite=True)
        print(f"  ✓ Saved Group 2 (reprojected to master WCS)")
        
        # Update group variables with reprojected versions for final combination
        group2_sigma = group2_sigma_reproj
        group2_median = group2_median_reproj
    
    # Clear group 2 from memory
    del group2_hdu
    
    group3_sigma, group3_median = process_group(group3_hdu, 3, filelist, date_dir, all_hdu_list[0].header, len(all_hdu_list), filter_name, filter_code)
    
    if group3_sigma is not None and group3_median is not None:
        # Reproject group results to master WCS
        print(f"  Reprojecting Group 3 to master WCS...")
        group3_sigma_reproj = wcs_project(group3_sigma, master_wcs)
        group3_median_reproj = wcs_project(group3_median, master_wcs)
        
        # Save Group 3 results
        hdr_g3 = all_hdu_list[0].header.copy()
        hdr_g3['HISTORY'] = f'Group 3 of 3: WCS projection + sigma-clipping (2-10 sigma) + combination ({len(group3_hdu)} files)'
        hdr_g3['HISTORY'] = f'Reprojected to master WCS from first file'
        hdu_g3_sigma = fits.PrimaryHDU(data=group3_sigma_reproj.data, header=group3_sigma_reproj.wcs.to_header())
        for key, val in hdr_g3.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g3_sigma.header:
                    hdu_g3_sigma.header[key] = val
        hdu_g3_sigma.writeto(os.path.join(date_dir, f'group3_stacked_image_sigma_clipped.fits'), overwrite=True)
        
        hdu_g3_median = fits.PrimaryHDU(data=group3_median_reproj.data, header=group3_median_reproj.wcs.to_header())
        for key, val in hdr_g3.items():
            if key not in ['SIMPLE', 'BITPIX', 'NAXIS', 'NAXIS1', 'NAXIS2', 'EXTEND']:
                if key not in hdu_g3_median.header:
                    hdu_g3_median.header[key] = val
        hdu_g3_median.writeto(os.path.join(date_dir, f'group3_stacked_image_median.fits'), overwrite=True)
        print(f"  ✓ Saved Group 3 (reprojected to master WCS)")
        
        # Update group variables with reprojected versions for final combination
        group3_sigma = group3_sigma_reproj
        group3_median = group3_median_reproj
    
    # Clear group 3 from memory
    del group3_hdu
    
    if group1_sigma is None or group2_sigma is None or group3_sigma is None:
        print(f"  Failed to process groups for {date}")
        continue
    
    print(f"\n  Step 3: Averaging group results...")
    
    # Final step: average the three group results
    final_combiner_sigma = Combiner([group1_sigma, group2_sigma, group3_sigma])
    final_image_sigma = final_combiner_sigma.average_combine()
    
    final_combiner_median = Combiner([group1_median, group2_median, group3_median])
    final_image_median = final_combiner_median.average_combine()
    
    # Prepare headers
    hdr = all_hdu_list[0].header.copy()
    hdr['HISTORY'] = f'Hierarchical reduction: {len(all_hdu_list)} frames in 3 groups'
    hdr['HISTORY'] = f'Each group: WCS projection + sigma-clipping (2-10 sigma) + combination'
    hdr['HISTORY'] = f'Final: Average of 3 group-combined images'
    
    num_combined = len(all_hdu_list)
    for key in ['EXPTIME', 'EXP_TIME', 'EXPOSURE', 'ITIME']:
        if key in hdr:
            try:
                original_exptime = float(hdr[key])
                hdr[key] = original_exptime * num_combined
                hdr['HISTORY'] = f'{key} scaled by {num_combined}x for combined exposure.'
            except Exception:
                pass
    
    hdr['NCOMBINE'] = num_combined
    hdr['REDUCEDAT'] = 'Palomar1'
    hdr['REDFILT'] = (filter_name, 'Filter name from FITS header')
    hdr['REDFCOD'] = (filter_code, 'Filter code from filename')
    
    # Write sigma-clipped average image
    output_filename_sigma = "stacked_image_sigma_clipped.fits"
    output_path_sigma = os.path.join(date_dir, output_filename_sigma)
    data_to_write_sigma = final_image_sigma.data.filled(np.nan) if np.ma.isMaskedArray(final_image_sigma.data) else final_image_sigma.data
    fits.PrimaryHDU(data=data_to_write_sigma, header=hdr).writeto(output_path_sigma, overwrite=True)
    total_reduced += 1
    
    # Write median image
    output_filename_median = "stacked_image_median.fits"
    output_path_median = os.path.join(date_dir, output_filename_median)
    data_to_write_median = final_image_median.data.filled(np.nan) if np.ma.isMaskedArray(final_image_median.data) else final_image_median.data
    fits.PrimaryHDU(data=data_to_write_median, header=hdr).writeto(output_path_median, overwrite=True)
    total_reduced += 1
    
    print(f"  ✓ Output files created:")
    print(f"    - {output_filename_sigma}")
    print(f"      Shape: {final_image_sigma.data.shape}, Combined from {num_combined} frames")
    print(f"    - {output_filename_median}")
    print(f"      Shape: {final_image_median.data.shape}, Combined from {num_combined} frames")
    
    # Clear all HDU data from memory
    del all_hdu_list

print(f"\n{'='*80}")
print(f"V-BAND REDUCTION COMPLETE!")
print(f"{'='*80}")
print(f"  Total files copied: {total_copied}")
print(f"  Total reduced images created: {total_reduced}")
print(f"  Output directory: {reduced_base_dir}")
print(f"{'='*80}\n")
