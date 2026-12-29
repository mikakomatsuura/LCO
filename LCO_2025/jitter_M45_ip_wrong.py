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
        'M45/ip/')


import os
import sys
import shutil

#from MontagePy.main    import *
#from MontagePy.archive import *

#from IPython.display import Image



file_names = glob.glob(dir+'elp*.fits.fz')


hdu_list = {}
for i in range(len(file_names)):
    hdu_list[i] = fits.open(file_names[i])[1]
    print(i, hdu_list[i].header['DATE-OBS'], 
             hdu_list[i].header['EXPTIME'], 
             hdu_list[i].header['FILTER'],
             hdu_list[i].header['RA'],
             hdu_list[i].header['DEC'])


#from FITS header of CH1
RA = 360. -101.565125746
#RA = -101.565125746  
Dec = -37.103406357500006

#RA = (17. + 13./60. + 44.4804/3600.) * 15.
#Dec = (-37. - 06./60. - 11.650/3600.)
Size = 19/3600. #degree

#Define pixel scale
#scale_def = 0.02 #arcsec this size is needed for the enlarged image
#scale_def = 2.0 #testrun arcsec for the whole image
#scale_def = 0.1
scale_def = 0.01

#scale_def = 4.72222227189275E-05 * 3600.

#Whole image

ra = RA
dec = Dec
size = Size

f.RepClip(data_path+'line_5p907_ch1_medium_bkgsub.fits', "HI5_907.fits", ra, dec, size, ImExt=1, conversion=None, pix_scale=scale_def)          #Check files, ImExt & scale
f.RepClip(data_path+'line_5p340_ch1_short_bkgsub.fits', "FeII_5_340.fits", ra, dec, size, ImExt=1, conversion=None, pix_scale=scale_def)          #Check files, ImExt & scale
f.RepClip(data_path+'line_6p908_ch1_long_bkgsub.fits', "H2_6_908.fits", ra, dec, size, ImExt=1, conversion=None, pix_scale=scale_def)          #Check files, ImExt & scale
f.RepClip(data_path+'line_7p812_ch2_short_background.fits', "PAH_7_812.fits", ra, dec, size, ImExt=1, conversion=None, pix_scale=scale_def)          #Check files, ImExt & scale
f.RepClip(alma_path+'13CO_12mACA_TP_integrated_ed.fits', "13CO_12mACA_TP.fits", ra, dec, size, ImExt=0, conversion=None, pix_scale=scale_def)          #Check files, ImExt & scale
