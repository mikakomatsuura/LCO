#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Query and find sorted FITS files by telescope, filter, and date.
"""

import os
import sys
from pathlib import Path

sorted_base = '/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC772/sorted/'

def list_telescopes():
    """List all available telescopes."""
    telescopes = [d for d in sorted(os.listdir(sorted_base)) 
                  if os.path.isdir(os.path.join(sorted_base, d))]
    return telescopes

def list_filters(telescope):
    """List all filters for a given telescope."""
    tel_path = os.path.join(sorted_base, telescope)
    if not os.path.isdir(tel_path):
        return []
    filters = [d for d in sorted(os.listdir(tel_path)) 
               if os.path.isdir(os.path.join(tel_path, d))]
    return filters

def list_dates(telescope, filter_name):
    """List all observation dates for a given telescope and filter."""
    filter_path = os.path.join(sorted_base, telescope, filter_name)
    if not os.path.isdir(filter_path):
        return []
    dates = [d for d in sorted(os.listdir(filter_path)) 
             if os.path.isdir(os.path.join(filter_path, d))]
    return dates

def list_files(telescope, filter_name, date):
    """List all FITS files for a given telescope, filter, and date."""
    date_path = os.path.join(sorted_base, telescope, filter_name, date)
    if not os.path.isdir(date_path):
        return []
    files = sorted([f for f in os.listdir(date_path) if f.endswith('.fits')])
    return files

def query_telescope(telescope):
    """Get summary for a specific telescope."""
    filters = list_filters(telescope)
    total_files = 0
    
    print(f"\nTelescope: {telescope}")
    print("=" * 70)
    
    for filter_name in filters:
        dates = list_dates(telescope, filter_name)
        filter_files = 0
        for date in dates:
            files = list_files(telescope, filter_name, date)
            filter_files += len(files)
        total_files += filter_files
        
        print(f"  {filter_name:>8}: {filter_files:>3} files, {len(dates):>2} dates")
    
    print("=" * 70)
    print(f"  Total: {total_files:>3} files, {len(filters):>2} filters")

def query_filter(telescope, filter_name):
    """Get summary for a specific filter."""
    dates = list_dates(telescope, filter_name)
    
    print(f"\nTelescope: {telescope}, Filter: {filter_name}")
    print("=" * 70)
    
    total_files = 0
    for date in dates:
        files = list_files(telescope, filter_name, date)
        total_files += len(files)
        print(f"  {date}: {len(files):>2} files")
    
    print("=" * 70)
    print(f"  Total: {total_files:>3} files across {len(dates)} dates")

def query_date(telescope, filter_name, date):
    """Get files for a specific date."""
    files = list_files(telescope, filter_name, date)
    
    print(f"\nTelescope: {telescope}, Filter: {filter_name}, Date: {date}")
    print("=" * 70)
    
    if not files:
        print("  No files found")
        return
    
    for f in files:
        full_path = os.path.join(sorted_base, telescope, filter_name, date, f)
        size = os.path.getsize(full_path)
        size_mb = size / (1024*1024)
        print(f"  {f} ({size_mb:.1f} MB)")
    
    print("=" * 70)
    print(f"  Total: {len(files)} files")

def main():
    """Interactive query tool."""
    print("\n" + "="*70)
    print("NGC 772 FITS DATA QUERY TOOL")
    print("="*70)
    
    if len(sys.argv) > 1:
        # Command-line query
        if sys.argv[1] == '--telescopes':
            print("\nAvailable Telescopes:")
            for tel in list_telescopes():
                query_telescope(tel)
        elif sys.argv[1] == '--telescope' and len(sys.argv) > 2:
            query_telescope(sys.argv[2])
        elif sys.argv[1] == '--filter' and len(sys.argv) > 3:
            query_filter(sys.argv[2], sys.argv[3])
        elif sys.argv[1] == '--files' and len(sys.argv) > 4:
            query_date(sys.argv[2], sys.argv[3], sys.argv[4])
        else:
            print("Usage:")
            print("  python query_sorted_fits.py --telescopes")
            print("  python query_sorted_fits.py --telescope <0.4m|1.0m|2.0m>")
            print("  python query_sorted_fits.py --filter <telescope> <filter_name>")
            print("  python query_sorted_fits.py --files <telescope> <filter> <YYYY-MM-DD>")
    else:
        # Interactive mode
        print("\nAvailable Commands:")
        print("  1. List all telescopes")
        print("  2. Query specific telescope")
        print("  3. Query specific filter")
        print("  4. List files for specific date")
        print("  5. Exit")
        
        while True:
            choice = input("\nEnter command (1-5): ").strip()
            
            if choice == '1':
                print("\nAvailable Telescopes:")
                for tel in list_telescopes():
                    query_telescope(tel)
            
            elif choice == '2':
                telescopes = list_telescopes()
                print("\nAvailable telescopes:", ", ".join(telescopes))
                tel = input("Enter telescope (e.g., 0.4m, 1.0m, 2.0m): ").strip()
                if tel in telescopes:
                    query_telescope(tel)
                else:
                    print("Invalid telescope!")
            
            elif choice == '3':
                tel = input("Enter telescope: ").strip()
                filters = list_filters(tel)
                if filters:
                    print(f"Available filters for {tel}: {', '.join(filters[:10])}")
                    if len(filters) > 10:
                        print(f"  (and {len(filters)-10} more)")
                    filter_name = input("Enter filter: ").strip()
                    if filter_name in filters:
                        query_filter(tel, filter_name)
                    else:
                        print("Invalid filter!")
                else:
                    print("No filters found for this telescope!")
            
            elif choice == '4':
                tel = input("Enter telescope: ").strip()
                filter_name = input("Enter filter: ").strip()
                dates = list_dates(tel, filter_name)
                if dates:
                    print(f"Available dates: {dates[:5]}")
                    if len(dates) > 5:
                        print(f"  (and {len(dates)-5} more)")
                    date = input("Enter date (YYYY-MM-DD): ").strip()
                    if date in dates:
                        query_date(tel, filter_name, date)
                    else:
                        print("Invalid date!")
                else:
                    print("No dates found!")
            
            elif choice == '5':
                print("Goodbye!")
                break
            
            else:
                print("Invalid choice!")

if __name__ == '__main__':
    main()
