#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 28 20:40:43 2025

@author: mikako
"""
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Dec 27 21:14:55 2025

@author: mikako
"""
from ccdproc import CCDData, wcs_project, Combiner
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
import numpy as np
import os
import matplotlib.pyplot as plt
import glob 


import sys
# insert at 1, 0 is the script path (or '' in REPL)
sys.path.insert(1, '/Users/mikako/python/mikako/SNR/SMC/')
#sys.path.insert(1, '/Users/mikako/python/mikako/JWST/Ring/NickCox/')


import Functions_modified as f
import ImageFunctions as imfunc


### PATH ####
# to call montage from Spyder, this path setting is needed
# If calling python from terminal, this does not need.
os.environ['PATH'] += ':/Users/mikako/bin/montage/bin'

dir = os.path.join('/Users/mikako/work/teaching/2025_ObsTech/LCO/data/',
        'M45/rp/')


import os
import sys
import shutil

#from MontagePy.main    import *
#from MontagePy.archive import *

#from IPython.display import Image

#file_names = glob.glob(dir+'elp*.fits')

#os.system('ls -1 ' + dir + '*.fits > file_names')


with open(dir + 'file_names', 'r') as f:
    file_names = [line.rstrip('\n') for line in f.readlines()]


header_layer = 0

hdu_list = {}
for i in range(len(file_names)):
    hdu_list[i] = fits.open(dir+file_names[i])[header_layer]
    print(i, hdu_list[i].header['DATE-OBS'], 
             hdu_list[i].header['RA'], 
             hdu_list[i].header['DEC'], 
             hdu_list[i].header['EXPTIME'], 
             hdu_list[i].header['FILTER'])


#change jittered image frame numbers
reproject_list = {}

file_list = list(range(0, 9))
out_fits = os.path.join(dir, 'stacked_image_region01.fits')

file_list = list(range(9, 18))
out_fits = os.path.join(dir, 'stacked_image_region02.fits')

file_list = list(range(18, 27))
out_fits = os.path.join(dir, 'stacked_image_region03.fits')

#close to the center
file_list = list(range(27, 36))
out_fits = os.path.join(dir, 'stacked_image_region04.fits')

#center
# pointing issue; the second last file has strange pointing
#file_list = list(range(36, 45))
file_list = list([36,37,38,39,40,41,42,44])
out_fits = os.path.join(dir, 'stacked_image_region05.fits')

file_list = list(range(45, 54))
out_fits = os.path.join(dir, 'stacked_image_region06.fits')


# pointing issue; 181 (4th file) 183 (7th file) isn't good either; 185 (8th file) is poor, too; 186 (9th file is also poor)
#file_list = list(range(54, 63))
file_list = list([54,58,59])
out_fits = os.path.join(dir, 'stacked_image_region07.fits')

file_list = list(range(63, 72))
out_fits = os.path.join(dir, 'stacked_image_region08.fits')

file_list = list(range(72, 81))
out_fits = os.path.join(dir, 'stacked_image_region09.fits')


hdu_list = {}
for i in file_list: 
    hdu_list[i] = fits.open(dir+file_names[i])[header_layer]
#    print(i, hdu_list[i].header['RA'], hdu_list[i].header['DEC'], hdu_list[i].header['FILTER'])
    print(i, file_names[i], hdu_list[i].header['RA'], hdu_list[i].header['DEC'], hdu_list[i].header['FILTER'])



for i in file_list:     
    ccd = CCDData(hdu_list[i].data, meta=hdu_list[i].header, unit=u.adu, wcs=WCS(hdu_list[i].header))
    reprojected_image = wcs_project(ccd, WCS(hdu_list[file_list[0]].header))
    reproject_list[i] = reprojected_image



#no jitter - simply add together
#reproject_list = {}
#for i in range(0, len(file_names)):  
#    ccd = CCDData(hdu_list[i].data, meta=hdu_list[i].header, unit=u.adu, wcs=WCS(hdu_list[i].header))
#    reproject_list[i] = ccd

# sigma clilpping
combiner = Combiner( list(reproject_list.values()))

combiner.sigma_clipping(low_thresh=2, high_thresh=10, func=np.ma.median)
final_image = combiner.average_combine()    
#final_image = combiner.median_combine()    


# Export the final combined image to FITS with header from HDU1
# Fill masked pixels with NaN if present before writing
data_to_write = final_image.data.filled(np.nan) if np.ma.isMaskedArray(final_image.data) else final_image.data
hdr = hdu_list[file_list[0]].header.copy()
hdr['HISTORY'] = 'Sigma-clipped average combination from frames 1-'+str(len(hdu_list))+'.'
# Update exposure-related keywords to reflect 4 combined frames
for key in ['EXPTIME', 'EXP_TIME', 'EXPOSURE', 'ITIME']:
        if key in hdr:
                try:
                        hdr[key] = float(hdr[key]) * len(hdu_list)
                        hdr['HISTORY'] = f'{key} scaled by ' + str(len(hdu_list))+'x for combined exposure.'
                except Exception:
                        pass
hdr['NCOMBINE'] = len(hdu_list)

fits.PrimaryHDU(data=data_to_write, header=hdr).writeto(out_fits, overwrite=True)


# Compare the original frame (HDU1) with the combined image
fig = plt.figure(figsize=[16,16])
ax1 = plt.subplot(1,2,1, projection=WCS(hdu_list[file_list[0]].header))
ax1.imshow(hdu_list[file_list[0]].data, origin='lower', vmin=40, vmax=60)
ax1.coords['ra'].set_axislabel('Right Ascension')
ax1.coords['dec'].set_axislabel('Declination')
ax1.set_title('Original (HDU1)')

ax2 = plt.subplot(1,2,2, projection=WCS(hdu_list[file_list[0]].header))
ax2.imshow(final_image.data, origin='lower', vmin=40, vmax=60)
ax2.coords['ra'].set_axislabel('Right Ascension')
ax2.coords['dec'].set_axislabel('Declination')
ax2.set_title('Combined (sigma-clipped)')

plt.tight_layout()
plt.show()



