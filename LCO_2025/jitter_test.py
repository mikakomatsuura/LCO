#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 25 09:52:14 2025

@author: mikako
"""
from ccdproc import CCDData, wcs_project, Combiner
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
from astropy.utils.data import get_pkg_data_filename
import numpy as np
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import aplpy as ap
import os
import matplotlib.pyplot as plt

### PATH ####
# to call montage from Spyder, this path setting is needed
# If calling python from terminal, this does not need.
os.environ['PATH'] += ':/Users/mikako/bin/montage/bin'
dir = '/Users/mikako/work/teaching/2025_ObsTech/LCO/data/NGC3201/NGC3201_B/'


hdu1 = fits.open(dir+'lsc0m476-sq34-20240410-0156-e91.fits.fz')[1]
hdu2 = fits.open(dir+'lsc0m476-sq34-20240410-0178-e91.fits.fz')[1]
hdu3 = fits.open(dir+'lsc0m476-sq34-20240410-0179-e91.fits.fz')[1]
hdu4 = fits.open(dir+'lsc0m476-sq34-20240410-0180-e91.fits.fz')[1]

print(hdu1.header['DATE-OBS'], hdu1.header['EXPTIME'], hdu1.header['FILTER'])
print(hdu2.header['DATE-OBS'], hdu2.header['EXPTIME'], hdu2.header['FILTER'])
print(hdu3.header['DATE-OBS'], hdu3.header['EXPTIME'], hdu3.header['FILTER'])
print(hdu4.header['DATE-OBS'], hdu4.header['EXPTIME'], hdu4.header['FILTER'])

###
#https://ccdproc.readthedocs.io/en/latest/image_combination.html#image-masks-and-clipping

# Build CCDData objects so wcs_project can access WCS metadata
ccd1 = CCDData(hdu1.data, meta=hdu1.header, unit=u.adu, wcs=WCS(hdu1.header))

ccd2 = CCDData(hdu2.data, meta=hdu2.header, unit=u.adu, wcs=WCS(hdu2.header))
reprojected_image2 = wcs_project(ccd2, WCS(hdu1.header))

ccd3 = CCDData(hdu3.data, meta=hdu3.header, unit=u.adu, wcs=WCS(hdu3.header))
reprojected_image3 = wcs_project(ccd3, WCS(hdu1.header))

ccd4 = CCDData(hdu4.data, meta=hdu4.header, unit=u.adu, wcs=WCS(hdu4.header))
reprojected_image4 = wcs_project(ccd4, WCS(hdu1.header))



ax1 = plt.subplot(1,2,1, projection=WCS(hdu1.header))
ax1.imshow(hdu1.data, origin='lower', vmin=-1., vmax=20.)
ax1.coords['ra'].set_axislabel('Right Ascension')
ax1.coords['dec'].set_axislabel('Declination')
ax1.set_title('frame 1')


ax2 = plt.subplot(1,2,2, projection=WCS(hdu1.header))
ax2.imshow(reprojected_image2, origin='lower', vmin=-1, vmax=20)
ax2.coords['ra'].set_axislabel('Right Ascension')
ax2.coords['dec'].set_axislabel('Declination')
ax2.set_title('frame2')

# comparing the original and projected image
ax1 = plt.subplot(1,2,1)
ax1.imshow(hdu2.data, origin='lower',vmin=-1, vmax=20)

ax2 = plt.subplot(1,2,2)
ax2.imshow(reprojected_image2, origin='lower', vmin=-1, vmax=20)


# sigma clilpping
combiner = Combiner([ccd1, reprojected_image2, reprojected_image3, reprojected_image4])
combiner.sigma_clipping(low_thresh=2, high_thresh=10)
final_image = combiner.average_combine()    


# Compare the original frame (HDU1) with the combined image
fig = plt.figure()
ax1 = plt.subplot(1,2,1, projection=WCS(hdu1.header))
ax1.imshow(hdu1.data, origin='lower', vmin=-1, vmax=20)
ax1.coords['ra'].set_axislabel('Right Ascension')
ax1.coords['dec'].set_axislabel('Declination')
ax1.set_title('Original (HDU1)')

ax2 = plt.subplot(1,2,2, projection=WCS(hdu1.header))
ax2.imshow(final_image.data, origin='lower', vmin=-1, vmax=20)
ax2.coords['ra'].set_axislabel('Right Ascension')
ax2.coords['dec'].set_axislabel('Declination')
ax2.set_title('Combined (sigma-clipped)')

plt.tight_layout()
plt.show()


# Export the final combined image to FITS with header from HDU1
# Fill masked pixels with NaN if present before writing
data_to_write = final_image.data.filled(np.nan) if np.ma.isMaskedArray(final_image.data) else final_image.data
hdr = hdu1.header.copy()
hdr['HISTORY'] = 'Sigma-clipped average combination from frames 1-4.'
# Update exposure-related keywords to reflect 4 combined frames
for key in ['EXPTIME', 'EXP_TIME', 'EXPOSURE', 'ITIME']:
	if key in hdr:
		try:
			hdr[key] = float(hdr[key]) * 4.0
			hdr['HISTORY'] = f'{key} scaled by 4x for combined exposure.'
		except Exception:
			pass
hdr['NCOMBINE'] = 4
out_fits = os.path.join(dir, 'stacked_image.fits')
fits.PrimaryHDU(data=data_to_write, header=hdr).writeto(out_fits, overwrite=True)


