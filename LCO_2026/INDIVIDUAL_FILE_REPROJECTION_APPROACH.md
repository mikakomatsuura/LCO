# Individual File Reprojection Approach - Palomar1 Reduction

## New Approach (v2 scripts)

Instead of grouping files and then reprojecting groups, the new approach processes each file individually:

### Processing Pipeline

```
Step 1: Read all files and define MASTER WCS
        └─ Master WCS from first file of entire dataset

Step 2: Reproject EACH FILE individually to master WCS
        ├─ File 1 → Reproject → Save (reprojected_individual/file1_reproj.fits)
        ├─ File 2 → Reproject → Save (reprojected_individual/file2_reproj.fits)
        ├─ File 3 → Reproject → Save (reprojected_individual/file3_reproj.fits)
        ├─ ... (18 files total)
        └─ File 18 → Reproject → Save (reprojected_individual/file18_reproj.fits)

Step 3: Read all reprojected files
        └─ Load each from disk into memory sequentially

Step 4: Apply sigma-clipping and combination
        ├─ Sigma-clipped average (2-10 sigma)
        └─ Median combination

Step 5: Save final stacked images
        ├─ stacked_image_sigma_clipped.fits
        └─ stacked_image_median.fits
```

## Key Advantages

### 1. Memory Efficiency
- **Serialized processing**: Only 1 file in memory at a time (except final combination)
- **Intermediate storage**: Reprojected files saved to disk immediately
- **Peak memory**: ~1-2 GB (instead of 39 GB without splitting)
- **Hierarchical reduction**: Process 18 files sequentially, not all at once

### 2. Quality Control
- **Individual inspection**: View each reprojected file for quality
- **Detailed tracking**: See which files are processed and saved
- **Failure recovery**: If one file fails, others still process

### 3. Coordinate System Correctness
- **Master WCS consistency**: All files in identical coordinate frame
- **Individual reprojection**: Each file properly aligned to master
- **No coordinate conflicts**: WCS headers clean and consistent

### 4. Flexibility
- **Intermediate products**: Reprojected individual files available for inspection
- **Alternative analyses**: Can use individual reprojected files directly
- **Reusable components**: Can re-read and re-process without re-projecting

## Output Directory Structure

```
0p4m_B_2026-12-09/
├── [18 original FITS files]  (copied from source)
├── stacked_image_sigma_clipped.fits  (final, all 18 combined)
├── stacked_image_median.fits         (final, all 18 combined)
└── reprojected_individual/
    ├── elp0m414-sq31-20261209-0164-e91_reproj.fits
    ├── elp0m414-sq31-20261209-0166-e91_reproj.fits
    ├── elp0m414-sq31-20261209-0168-e91_reproj.fits
    ├── ... (18 files total)
    └── elp0m414-sq31-20261209-0198-e91_reproj.fits
```

## Processing Steps Explained

### Step 1: Define Master WCS
```python
master_wcs = WCS(all_hdu_list[sorted(all_hdu_list.keys())[0]].header)
```
- Uses first file's WCS as reference for all reprojections
- Consistent across all 18 files
- Same WCS used in final combination

### Step 2: Reproject Individual Files
```python
for idx, filename in enumerate(filelist):
    # Read file
    with fits.open(filepath) as hdul:
        ccd = CCDData(hdul[1].data, meta=hdul[1].header, unit=u.adu, wcs=WCS(hdul[1].header))
    
    # Reproject to master WCS
    reprojected = wcs_project(ccd, master_wcs)
    
    # Save immediately
    hdu = fits.PrimaryHDU(data=reprojected.data, header=reprojected.wcs.to_header())
    hdu.writeto(reproj_dir + filename_reproj, overwrite=True)
```
- Process one file at a time
- Reproject to master WCS
- Save to disk immediately (frees memory)
- Repeat for all 18 files

### Step 3: Read Reprojected Files
```python
for reproj_filepath in reproj_files:
    with fits.open(reproj_filepath) as hdul:
        reproj_data_list.append((hdul[0].data, hdul[0].header))
```
- Load only needed files
- In master WCS coordinate system
- Ready for combination

### Step 4: Sigma-Clipping & Combination
```python
combiner = Combiner(ccd_list)
combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
final_image = combiner.average_combine()  # Sigma-clipped average
final_median = combiner.median_combine()  # Median
```
- All files in identical WCS frame
- Sigma-clipping removes outliers
- Median combination for robustness

### Step 5: Save Final Images
```python
hdu_sigma.writeto('stacked_image_sigma_clipped.fits', overwrite=True)
hdu_median.writeto('stacked_image_median.fits', overwrite=True)
```
- Final stacked images in master WCS
- Complete FITS headers with WCS info

## Memory Usage Profile

### Without Splitting
- Load 18 × 288 MB files = **5.2 GB**
- WCS projection overhead = **~10 GB**
- Combining overhead = **~24 GB**
- **Peak: ~39 GB** ⚠️ Kernel dies

### With Individual Reprojection (v2)
- **Step 2 (Reprojection)**:
  - File 1: 288 MB read → reproject → 288 MB save → memory cleared
  - File 2: 288 MB read → reproject → 288 MB save → memory cleared
  - ... repeat for 18 files
  - **Peak: ~300-500 MB**
  
- **Step 3 (Read reprojected)**:
  - Load all 18 × 288 MB = **5.2 GB** (but only during combining)
  - **Peak: ~6 GB**
  
- **Overall Peak: ~6 GB** ✓ Easily manageable

## Processing Time Estimates

For 18 × 300-second exposures of 6000×6000 pixels:

| Step | Time | Notes |
|------|------|-------|
| Read & WCS definition | ~30 sec | Sequential reads |
| Reproject (18 files) | ~5-10 min | ~20 sec per file |
| Read reprojected files | ~1 min | Sequential disk reads |
| Sigma-clipping & combine | ~2-3 min | In-memory processing |
| Save final images | ~30 sec | Disk I/O |
| **Total** | **~10-15 min** | Manageable |

## Comparison with Previous Approaches

### Previous (3-group hierarchical with master WCS reprojection)
- ✓ Reduced memory (3 groups at once)
- ✓ Master WCS reprojection before saving
- ✗ Complex workflow (process → reproject → save → combine)
- ✗ 3 group files in memory during final combination

### New (Individual file reprojection)
- ✓ Minimal memory (1 file at a time)
- ✓ Master WCS reprojection before saving
- ✓ Simple workflow (reproject each → save → read all → combine)
- ✓ Straightforward debugging
- ✓ Flexible intermediate products
- ✓ Better quality control at each step

## File Naming Convention

**Original**: `elp0m414-sq31-20261209-0164-e91.fits.fz`
**Reprojected**: `elp0m414-sq31-20261209-0164-e91_reproj.fits`

Changes:
- `.fz` compressed format → uncompressed `.fits`
- Added `_reproj` suffix to indicate reprojection
- Located in `reprojected_individual/` subdirectory

## Usage

### Run B-band reduction
```bash
python3 reduce_Palomar1_B_band_split_v2.py
```

### Run V-band reduction
```bash
python3 reduce_Palomar1_V_band_split_v2.py
```

Both process 18 files each with individual WCS reprojection.

## Quality Checks

After running, verify:
1. `reprojected_individual/` contains 18 `.fits` files
2. Each file has correct WCS headers (CRPIX, CRVAL, CD matrix)
3. All files have same coordinate frame
4. `stacked_image_sigma_clipped.fits` created
5. `stacked_image_median.fits` created
6. Final images have same WCS as individual files

