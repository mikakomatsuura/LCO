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
#sys.path.insert(1, '/Users/mikako/python/mikako/SNR/SMC/')
#sys.path.insert(1, '/Users/mikako/python/mikako/JWST/Ring/NickCox/')


#import Functions_modified as f
#import ImageFunctions as imfunc


### PATH ####
# to call montage from Spyder, this path setting is needed
# If calling python from terminal, this does not need.
#os.environ['PATH'] += ':/Users/mikako/bin/montage/bin'

dir = os.path.join('/Users/mikako/work/teaching/2025_ObsTech/LCO/data/',
        'TCrB/')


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

#file_list = list(range(4)) + list(range(8, 12))
#out_fits = os.path.join(dir, 'stacked_image_251218_V.fits')

#file_list = list(range(4, 8)) + list(range(12, 16))
#out_fits = os.path.join(dir, 'stacked_image_251218_B.fits')

#file_list = list(range(16, 20)) + list(range(24, 28))
#out_fits = os.path.join(dir, 'stacked_image_251220_V.fits')

#file_list = list(range(20, 24)) + list(range(28, 32))
#out_fits = os.path.join(dir, 'stacked_image_251220_B.fits')

#file_list = list(range(32, 36)) + list(range(40, 44))
#out_fits = os.path.join(dir, 'stacked_image_251222_V.fits')

#file_list = list(range(36, 40)) + list(range(44, 48))
#out_fits = os.path.join(dir, 'stacked_image_251222_B.fits')

#extra file
#file_list = list(range(48, 54)) + list(range(58, 62))
#out_fits = os.path.join(dir, 'stacked_image_251224_V.fits')

#file_list = list(range(54, 58)) + list(range(62, 66))
#out_fits = os.path.join(dir, 'stacked_image_251224_B.fits')

file_list = list(range(66, 70)) + list(range(74, 78))
out_fits = os.path.join(dir, 'stacked_image_251226_V.fits')

file_list = list(range(70, 74)) + list(range(78, 82))
out_fits = os.path.join(dir, 'stacked_image_251226_B.fits')

file_list = list(range(82, 86)) + list(range(90, 94))
out_fits = os.path.join(dir, 'stacked_image_251230_V.fits')

file_list = list(range(86, 90)) + list(range(94, 98))
out_fits = os.path.join(dir, 'stacked_image_251230_B.fits')

file_list = list(range(98, 102)) + list(range(106, 110))
out_fits = os.path.join(dir, 'stacked_image_260103_V.fits')

file_list = list(range(102, 106)) + list(range(110, 114))
out_fits = os.path.join(dir, 'stacked_image_260103_B.fits')

file_list = list(range(114, 118)) + list(range(122, 126))
out_fits = os.path.join(dir, 'stacked_image_260105_V.fits')

file_list = list(range(118, 122)) + list(range(126, 130))
out_fits = os.path.join(dir, 'stacked_image_260105_B.fits')

file_list = list(range(130, 134)) + list(range(138, 142))
out_fits = os.path.join(dir, 'stacked_image_260113_V.fits')

file_list = list(range(142, 146)) + list(range(150, 154))
out_fits = os.path.join(dir, 'stacked_image_260113_B.fits')

#fewer files
file_list = list(range(154, 158)) 
out_fits = os.path.join(dir, 'stacked_image_260115_V.fits')

#fewer files
file_list = list(range(158, 162)) 
out_fits = os.path.join(dir, 'stacked_image_260115_B.fits')

file_list = list(range(162, 166)) + list(range(170, 174))
out_fits = os.path.join(dir, 'stacked_image_260117_V.fits')

file_list = list(range(166, 170)) + list(range(174, 178))
out_fits = os.path.join(dir, 'stacked_image_260117_B.fits')

file_list = list(range(178, 182)) + list(range(186, 190))
out_fits = os.path.join(dir, 'stacked_image_260101_V.fits')

file_list = list(range(182, 186)) + list(range(190, 194))
out_fits = os.path.join(dir, 'stacked_image_260101_B.fits')

file_list = list(range(194, 198)) + list(range(202, 206))
out_fits = os.path.join(dir, 'stacked_image_260119_V.fits')

file_list = list(range(198, 202)) + list(range(206, 210))
out_fits = os.path.join(dir, 'stacked_image_260119_B.fits')

#not really good pointing
file_list = list(range(210, 214)) + list(range(218, 222))
out_fits = os.path.join(dir, 'stacked_image_260125_V.fits')

#not really good pointing
file_list = list(range(214, 218)) + list(range(222, 226))
out_fits = os.path.join(dir, 'stacked_image_260125_B.fits')

#not really good pointing
file_list = list(range(226, 230)) + list(range(234, 238))
out_fits = os.path.join(dir, 'stacked_image_260127_V.fits')

#not really good pointing
file_list = list(range(230, 234)) + list(range(238, 242))
out_fits = os.path.join(dir, 'stacked_image_260127_B.fits')

file_list = list(range(242, 246)) + list(range(250, 254))
out_fits = os.path.join(dir, 'stacked_image_260129_V.fits')

file_list = list(range(246, 250)) + list(range(254, 258))
out_fits = os.path.join(dir, 'stacked_image_260129_B.fits')



hdu_list = {}
for i in file_list: 
    hdu_list[i] = fits.open(dir+file_names[i])[header_layer]
    print(i, file_names[i], hdu_list[i].header['DATE-OBS'],hdu_list[i].header['RA'], hdu_list[i].header['DEC'], hdu_list[i].header['FILTER'])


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
ax1.imshow(hdu_list[file_list[0]].data, origin='lower', vmin=1, vmax=10)
ax1.coords['ra'].set_axislabel('Right Ascension')
ax1.coords['dec'].set_axislabel('Declination')
ax1.set_title('Original (HDU1)')

ax2 = plt.subplot(1,2,2, projection=WCS(hdu_list[file_list[0]].header))
ax2.imshow(final_image.data, origin='lower', vmin=1, vmax=10)
ax2.coords['ra'].set_axislabel('Right Ascension')
ax2.coords['dec'].set_axislabel('Declination')
ax2.set_title('Combined (sigma-clipped)')

plt.tight_layout()
plt.show()


