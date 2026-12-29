# Palomar1 Group Export - Usage Guide

## Overview
The updated Palomar1 B-band and V-band split reduction scripts now save intermediate group results to FITS files. This allows you to inspect and analyze the hierarchical reduction process at each level.

## What Gets Saved

### For B-Band (reduce_Palomar1_B_band_split.py)
- **Input**: 18 B-band files (2026-12-09, filter sq31, 1.5h exposure)
- **Groups**: 3 groups of 6 files each
- **Output per group**:
  - `group1_stacked_image_sigma_clipped.fits`
  - `group1_stacked_image_median.fits`
  - `group2_stacked_image_sigma_clipped.fits`
  - `group2_stacked_image_median.fits`
  - `group3_stacked_image_sigma_clipped.fits`
  - `group3_stacked_image_median.fits`
- **Final output**:
  - `stacked_image_sigma_clipped.fits` (average of 3 group sigma results)
  - `stacked_image_median.fits` (average of 3 group median results)

### For V-Band (reduce_Palomar1_V_band_split.py)
- **Input**: 18 V-band files (2026-12-09, filter sq31, 9.0m exposure)
- **Groups**: 3 groups of 6 files each
- **Output**: Same structure as B-band

## Output Directory
All files are saved to:
```
/Users/mikako/work/teaching/2026_ObsTech/LCO/data/Palomar1/reduced/{telescope}_{filter}_{date}/
```

Example for B-band:
```
/Users/mikako/work/teaching/2026_ObsTech/LCO/data/Palomar1/reduced/0p4m_B_2026-12-09/
```

## Processing Steps

Each group goes through:
1. **WCS Projection**: Reproject all frames to reference WCS from first frame in group
2. **Sigma-Clipping**: Apply 2-10 sigma clipping with sigma_clipping() method
3. **Combination**: Create both sigma-clipped average AND median from clipped data
4. **Export**: Save both results to FITS files with metadata headers

## FITS Header Information

Each group file includes HISTORY entries:
```
HISTORY: Group N of 3: WCS projection + sigma-clipping (2-10 sigma) + combination (6 files)
```

## Quality Control Workflow

1. Run the reduction script:
   ```bash
   python3 reduce_Palomar1_B_band_split.py
   ```

2. Inspect group results:
   - View group1_stacked_image_sigma_clipped.fits
   - View group1_stacked_image_median.fits
   - Compare with group2 and group3 results

3. Check final combined image:
   - View stacked_image_sigma_clipped.fits
   - View stacked_image_median.fits

4. If a group looks problematic, you can:
   - Use an alternative group result as final image
   - Re-run with adjusted sigma-clipping thresholds
   - Investigate which files in that group are causing issues

## Memory Usage

The hierarchical split approach:
- Processes 6 files at a time per group (instead of all 18)
- Clears group data from memory after saving
- Peak memory: ~13 GB (instead of ~39 GB without splitting)
- Total processing time: Longer due to multiple WCS projections, but manageable

## Comparison: Sigma-Clipped vs. Median

- **Sigma-Clipped Average**: Better for data with outliers from cosmic rays
  - File: `group{N}_stacked_image_sigma_clipped.fits`
  
- **Median**: More robust to bad pixels and extreme outliers
  - File: `group{N}_stacked_image_median.fits`

Both are computed for each group and the final combined result.

## Re-Running

The scripts use `overwrite=True`, so you can re-run them:
```bash
python3 reduce_Palomar1_B_band_split.py
python3 reduce_Palomar1_V_band_split.py
```

All intermediate and final FITS files will be regenerated.

## File Size Expectations

For 18 x 6000x6000 pixel images (~288 MB per file):
- Each group result: ~288 MB per file (sigma-clipped + median = 576 MB per group)
- Total per band: ~1.7 GB intermediate + 576 MB final = ~2.3 GB total
- Both B and V bands: ~4.6 GB combined

## Troubleshooting

If a group fails to process:
- Check output for specific error messages in that group
- Verify source files exist in `/Users/mikako/work/teaching/2026_ObsTech/LCO/data/Palomar1/all_data/`
- Check that FITS headers are readable (try `fitsinfo` command)
- Review WCS projection errors (may indicate bad astrometry in source)

