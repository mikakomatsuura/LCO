#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sort FITS files by telescope size, filter (from FITS header), and observation date.
Uses human-readable filter names (e.g., 'B', 'V', 'rp', 'ip') from FITS headers.
Dates come from filenames and may differ from DATE-OBS in UTC.
"""

import os
import re
from pathlib import Path
from collections import defaultdict
from astropy.io import fits

# Source and destination directories
source_dir = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2264/all_data/'
dest_base = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2264/sorted/'

# FITS filename pattern: {site}{aperture}-{filter_code}-{date}-{sequence}-e91.fits[.fz]
# Example: coj0m403-kb23-20221128-0076-e91.fits or coj0m403-kb23-20221128-0076-e91.fits.fz
pattern = r'[a-z]{3}(\d+m\d+)-(\w+)-(\d{8})-(\d+)-e91\.fits(?:\.fz)?'

def parse_fits_filename(filename):
    """Extract telescope and date from FITS filename."""
    match = re.match(pattern, filename)
    if match:
        telescope = match.group(1)  # e.g., '0m403', '1m003', '2m002'
        filter_code = match.group(2)  # e.g., 'kb23', 'fa19', 'fl11'
        date_str = match.group(3)   # e.g., '20221128'
        sequence = match.group(4)   # e.g., '0076'
        
        # Parse date into year-month-day
        year = date_str[:4]
        month = date_str[4:6]
        day = date_str[6:8]
        date = f"{year}-{month}-{day}"
        
        return telescope, filter_code, date, sequence
    return None

def get_filter_name_from_header(filepath):
    """Extract human-readable filter name from FITS header."""
    try:
        hdul = fits.open(filepath)
        
        # Try to read from HDU 1 (SCI extension) first, then fallback to HDU 0
        for hdu_index in [1, 0]:
            if hdu_index < len(hdul):
                header = hdul[hdu_index].header
                
                # Try different filter keywords in order
                for key in ['FILTER', 'FILTER1', 'FILTER2']:
                    filter_name = header.get(key, None)
                    if filter_name and str(filter_name).upper() not in ['NOTPRESENT', 'AIR', 'NONE', '']:
                        filter_name = str(filter_name).strip()
                        hdul.close()
                        return filter_name
        
        # If no valid filter found, use a default
        hdul.close()
        return 'UNKNOWN'
    
    except Exception as e:
        print(f"Warning: Could not read header from {os.path.basename(filepath)}: {e}")
        return 'UNKNOWN'

def get_exposure_time_from_header(filepath):
    """Extract exposure time (in seconds) from FITS header."""
    try:
        hdul = fits.open(filepath)
        
        # Try to read from HDU 1 (SCI extension) first, then fallback to HDU 0
        for hdu_index in [1, 0]:
            if hdu_index < len(hdul):
                header = hdul[hdu_index].header
                
                # Try different exposure time keywords
                for key in ['EXPTIME', 'EXPOSURE', 'EXP']:
                    exptime = header.get(key, None)
                    if exptime is not None:
                        hdul.close()
                        return float(exptime)
        
        # Default to 0 if not found
        hdul.close()
        return 0.0
    
    except Exception as e:
        print(f"Warning: Could not read exposure time from {os.path.basename(filepath)}: {e}")
        return 0.0

def extract_telescope_size(telescope):
    """Extract aperture size from telescope code."""
    # e.g., '0m403' -> 0.4m, '1m003' -> 1.0m, '2m002' -> 2.0m
    match = re.match(r'(\d)m(\d+)', telescope)
    if match:
        main_size = match.group(1)
        # Map to standardized size
        if main_size == '0':
            return '0.4m'
        elif main_size == '1':
            return '1.0m'
        elif main_size == '2':
            return '2.0m'
    return 'unknown'

def format_exposure_time(seconds):
    """Format exposure time in human-readable format."""
    if seconds < 60:
        return f"{seconds:.1f}s"
    elif seconds < 3600:
        minutes = seconds / 60
        return f"{minutes:.1f}m"
    else:
        hours = seconds / 3600
        return f"{hours:.1f}h"

def write_detailed_index(file_tree):
    """Write DETAILED_INDEX.txt organized by human-readable filter name with exposure times."""
    # Write to parent directory (NGC2264) not sorted/
    parent_dir = os.path.dirname(dest_base.rstrip('/'))
    index_path = os.path.join(parent_dir, 'DETAILED_INDEX.txt')
    
    # Structure: {filter_label: {date: [(telescope_size, num_files, total_exptime)]}}
    filter_label_index = defaultdict(lambda: defaultdict(list))
    
    for telescope_size in file_tree.keys():
        for filter_label in file_tree[telescope_size].keys():
            for date in file_tree[telescope_size][filter_label].keys():
                files_data = file_tree[telescope_size][filter_label][date]
                num_files = len(files_data)
                total_exptime = sum(exptime for _, exptime in files_data)
                filter_label_index[filter_label][date].append((telescope_size, num_files, total_exptime))
    
    # Create a mapping from filter_name to list of filter_labels
    # filter_label is "filter_name_filter_code", so we can extract both
    filter_name_to_labels = defaultdict(list)
    for filter_label in filter_label_index.keys():
        # filter_label format: "B_kb27" or "R_fa19"
        filter_name = filter_label.split('_')[0]
        if filter_label not in filter_name_to_labels[filter_name]:
            filter_name_to_labels[filter_name].append(filter_label)
    
    # Sort filter labels within each filter name
    for filter_name in filter_name_to_labels:
        filter_name_to_labels[filter_name].sort()
    
    with open(index_path, 'w') as f:
        f.write("=" * 90 + "\n")
        f.write("FITS DATA DETAILED INDEX BY FILTER\n")
        f.write("=" * 90 + "\n")
        f.write("Target: NGC 2264 observations\n")
        f.write("Format: Human-Readable Filter (grouped by filter type, with filter codes shown)\n")
        f.write("Dates: Filename dates (may differ from DATE-OBS in UTC)\n")
        f.write("=" * 90 + "\n\n")
        
        grand_total_files = 0
        grand_total_exptime = 0.0
        
        # Sort by filter name (e.g., B, V, gp, ip, rp, zs)
        for filter_name in sorted(filter_name_to_labels.keys()):
            filter_labels = filter_name_to_labels[filter_name]
            
            # Group all data for this filter name across all its labels
            combined_dates = defaultdict(lambda: ([], 0.0))  # (telescopes_list, total_exptime)
            filter_name_total_files = 0
            filter_name_total_exptime = 0.0
            all_dates = set()
            
            for filter_label in filter_labels:
                filter_dates = sorted(filter_label_index[filter_label].keys())
                all_dates.update(filter_dates)
                
                for date in filter_dates:
                    for telescope_size, num_files, total_exptime in filter_label_index[filter_label][date]:
                        tele_list, exp_time = combined_dates[date]
                        tele_list.append((filter_label, telescope_size, num_files))
                        combined_dates[date] = (tele_list, exp_time + total_exptime)
                        filter_name_total_files += num_files
                        filter_name_total_exptime += total_exptime
            
            # Write filter group header
            if len(filter_labels) == 1:
                f.write(f"FILTER: {filter_name} ({filter_labels[0].split('_')[1]})\n")
            else:
                # Extract codes from labels
                codes = [label.split('_')[1] for label in filter_labels]
                f.write(f"FILTER: {filter_name} (codes: {', '.join(codes)})\n")
            
            f.write(f"  Total Files: {filter_name_total_files}\n")
            f.write(f"  Total Exposure Time: {format_exposure_time(filter_name_total_exptime)}\n")
            f.write(f"  Observation Dates ({len(all_dates)}):\n")
            
            # Write dates sorted chronologically
            for date in sorted(all_dates):
                tele_list, date_total_exptime = combined_dates[date]
                date_total_files = sum(num_files for _, _, num_files in tele_list)
                
                # Format telescope details with filter codes
                details_parts = []
                for filter_label, telescope_size, num_files in tele_list:
                    code = filter_label.split('_')[1]
                    details_parts.append(f"{telescope_size}[{code}]({num_files}f)")
                details_str = " + ".join(details_parts)
                
                f.write(f"    - {date}: {date_total_files} file(s) [{details_str}] - Exposure: {format_exposure_time(date_total_exptime)}\n")
            
            f.write(f"\n")
            grand_total_files += filter_name_total_files
            grand_total_exptime += filter_name_total_exptime
        
        f.write("=" * 90 + "\n")
        f.write(f"GRAND TOTAL: {grand_total_files} files  |  Total Exposure: {format_exposure_time(grand_total_exptime)}\n")
        f.write("=" * 90 + "\n")
    
    print(f"\n✓ Created DETAILED_INDEX.txt")


def organize_fits_files():
    """Organize FITS files by telescope, filter (from header), and date."""
    
    # Create destination base directory
    os.makedirs(dest_base, exist_ok=True)
    
    # Collect files by telescope, filter (from header), and date
    # Structure: {telescope_size: {filter_label: {date: [(filename, exptime), ...]}}}
    file_tree = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    
    # Map filter codes to human-readable filter names
    # Structure: {filter_code: filter_name}
    filter_code_to_name = {}
    
    # List all FITS files (both .fits and .fits.fz)
    fits_files = sorted([f for f in os.listdir(source_dir) if f.endswith('.fits') or f.endswith('.fits.fz')])
    
    print(f"Found {len(fits_files)} FITS files\n")
    print("Reading FITS headers and extracting filter information...")
    
    # Parse and organize files
    for idx, filename in enumerate(fits_files, 1):
        parsed = parse_fits_filename(filename)
        if parsed:
            telescope, filter_code, date, sequence = parsed
            telescope_size = extract_telescope_size(telescope)
            
            # Read filter name from FITS header
            filepath = os.path.join(source_dir, filename)
            filter_name = get_filter_name_from_header(filepath)
            exptime = get_exposure_time_from_header(filepath)
            
            # Store the mapping of filter code to human-readable name
            if filter_code not in filter_code_to_name:
                filter_code_to_name[filter_code] = filter_name
            
            # Create a combined filter label: human name + code (underscore-separated for Linux compatibility)
            filter_label = f"{filter_name}_{filter_code}"
            
            file_tree[telescope_size][filter_label][date].append((filename, exptime))
            
            # Progress indicator
            if idx % 50 == 0:
                print(f"  Processed {idx}/{len(fits_files)} files...")
        else:
            print(f"Warning: Could not parse filename: {filename}")
    
    print(f"  Processed {len(fits_files)}/{len(fits_files)} files.")
    
    # Create directory structure and copy/link files
    total_organized = 0
    
    for telescope_size in sorted(file_tree.keys()):
        telescope_dir = os.path.join(dest_base, telescope_size)
        os.makedirs(telescope_dir, exist_ok=True)
        
        print(f"\n{'='*70}")
        print(f"Telescope: {telescope_size}")
        print(f"{'='*70}")
        
        for filter_label in sorted(file_tree[telescope_size].keys()):
            filter_dir = os.path.join(telescope_dir, filter_label)
            os.makedirs(filter_dir, exist_ok=True)
            
            print(f"\n  Filter: {filter_label}")
            
            for date in sorted(file_tree[telescope_size][filter_label].keys()):
                date_dir = os.path.join(filter_dir, date)
                os.makedirs(date_dir, exist_ok=True)
                
                files_data = file_tree[telescope_size][filter_label][date]
                total_exptime = sum(exptime for _, exptime in files_data)
                print(f"    {date}: {len(files_data)} file(s), Total exptime: {total_exptime:.1f}s")
                
                # Create symbolic links in the organized structure
                for filename, _ in files_data:
                    src = os.path.join(source_dir, filename)
                    dst = os.path.join(date_dir, filename)
                    
                    # Remove existing link if it exists
                    if os.path.islink(dst) or os.path.exists(dst):
                        os.remove(dst)
                    
                    # Create symbolic link
                    os.symlink(src, dst)
                    total_organized += 1
    
    print(f"\n{'='*70}")
    print(f"Organization complete!")
    print(f"Total files organized: {total_organized}")
    print(f"Output directory: {dest_base}")
    print(f"{'='*70}\n")
    
    # Print summary statistics
    print("\nSummary Statistics:")
    print("-" * 70)
    for telescope_size in sorted(file_tree.keys()):
        total_files = sum(
            len(files_data)
            for filter_dict in file_tree[telescope_size].values()
            for files_data in filter_dict.values()
        )
        num_filters = len(file_tree[telescope_size])
        total_dates = sum(
            len(file_tree[telescope_size][f])
            for f in file_tree[telescope_size]
        )
        print(f"{telescope_size:>8}: {total_files:>3} files, {num_filters:>2} filters, {total_dates:>3} unique dates")
    
    # Generate DETAILED_INDEX.txt
    write_detailed_index(file_tree)

if __name__ == '__main__':
    organize_fits_files()
