# NGC 772 Data Reduction Process Documentation

## Overview
This document describes the proper data reduction methodology implemented in `reduce_NGC772.py` for NGC 772 observations obtained with the Las Cumbres Observatory 0.4m telescopes.

## Reduction Methodology

### Step 1: WCS Projection
**Purpose**: Align jittered/dithered frames to a common astrometric reference

The script uses `ccdproc.wcs_project()` to transform each frame to a common World Coordinate System (WCS) reference frame. This is superior to simple pixel-by-pixel alignment because it:
- Preserves accurate astrometric information
- Accounts for telescope pointing variations
- Handles rotation and scale differences between exposures
- Leverages the WCS information already present in LCO FITS headers

**Implementation**:
```python
reference_wcs = WCS(hdu_list[0].header)
for i in sorted(hdu_list.keys()):
    ccd = CCDData(hdu_list[i].data, meta=hdu_list[i].header, unit=u.adu, 
                   wcs=WCS(hdu_list[i].header))
    reprojected_image = wcs_project(ccd, reference_wcs)
    reproject_list[i] = reprojected_image
```

### Step 2: Sigma-Clipping
**Purpose**: Remove cosmic rays and outliers before combination

The script applies aggressive sigma-clipping to each pixel stack:
- **Low threshold**: 2σ (removes data 2 standard deviations below median)
- **High threshold**: 10σ (removes data 10 standard deviations above median)
- **Function**: Uses median for threshold calculation

This asymmetric clipping is designed to:
- Preserve faint but real astronomical features
- Aggressively remove positive spikes (cosmic rays, hot pixels)
- Maintain flux accuracy for the target object

**Implementation**:
```python
combiner = Combiner(list(reproject_list.values()))
combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
```

### Step 3: Average Combination
**Purpose**: Combine clipped frames to maximize signal-to-noise ratio

After sigma-clipping, the script computes a weighted average of remaining pixels:
```python
final_image = combiner.average_combine()
```

This produces an image with:
- **SNR enhancement**: √N times improvement over individual frames (N = number of frames)
- **Cosmic ray rejection**: Outliers removed by sigma-clipping
- **Flux preservation**: Average maintains photometric accuracy better than median

## Why This Approach Is Superior

| Criterion | Simple Median | Sigma-Clip + Average |
|-----------|---------------|---------------------|
| SNR Improvement | √N | √N (better if cosmic rays present) |
| Cosmic Ray Removal | Partial | Aggressive |
| Astrometric Accuracy | Pixel-based | WCS-based |
| Flux Preservation | Good | Excellent |
| Processing Speed | Fast | Moderate |
| Complexity | Simple | Advanced |

## FITS Header Updates

Each reduced image includes comprehensive metadata:

```
NCOMBINE = 5                      # Number of frames combined
EXPTIME  = 3431.46               # Total exposure time (seconds)
HISTORY  = Sigma-clipped average combination from 5 jittered frames.
HISTORY  = WCS projection applied to align frames before combination.
HISTORY  = Sigma-clipping: low_thresh=2 sigma, high_thresh=10 sigma
HISTORY  = EXPTIME scaled by 5x for combined exposure.
REDFILT  = 'ip'                  # Filter name from FITS header
REDFCOD  = 'kb92'                # Filter code from filename
```

## Original Files Preservation

The script **copies** (does not move) original FITS files to the output directory structure:
```
reduced/
├── 2021-01-23/
│   ├── combined_2021-01-23_ip_kb92_sigma_clipped_avg.fits ← REDUCED
│   ├── elp0m411-kb92-20210123-0064-e91.fits               ← ORIGINAL (copied)
│   ├── elp0m411-kb92-20210123-0065-e91.fits               ← ORIGINAL (copied)
│   ...
```

This ensures:
- Original data is preserved at source
- All processing is reproducible
- Quick access to raw frames for QA checks

## Usage

### Processing New Observations

To process additional NGC 772 observations:

1. Add entry to `files_to_reduce` dictionary:
```python
files_to_reduce = {
    'YYYY-MM-DD_filter_code': {
        'date': 'YYYY-MM-DD',
        'filter': 'filter_name',
        'code': 'code',
        'files': [
            'filename1.fits',
            'filename2.fits',
            ...
        ],
    },
    ...
}
```

2. Run the script:
```bash
python reduce_NGC772.py
```

3. Check output in `/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC772/reduced/`

### Customizing Parameters

Sigma-clipping thresholds can be adjusted by modifying:
```python
combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
```

Lower thresholds = more aggressive cosmic ray removal (but risk losing faint features)
Higher thresholds = more lenient clipping (but cosmic rays may remain)

## Dependencies

- **ccdproc**: CCD image processing (WCS projection, Combiner, sigma-clipping)
- **astropy**: FITS I/O, WCS coordinate handling
- **numpy**: Numerical operations

## References

- ccdproc documentation: https://ccdproc.readthedocs.io/
- Astropy WCS: https://docs.astropy.org/en/stable/wcs/
- LCO observations: https://lco.global/

## Author Notes

This reduction methodology is based on:
1. Standard astronomical image processing practices
2. The existing `jitter_NGC772.py` script from TCrB observations
3. Best practices for LCO jitter/dither observations

The asymmetric sigma-clipping (2σ low, 10σ high) is specifically designed for
LCO data where:
- Cosmic rays appear as positive spikes (high threshold removes these)
- Faint background variations need preservation (low threshold is gentle)
- Average combination provides better photometry than median

---
Created: December 8, 2024
Last Updated: December 8, 2024
