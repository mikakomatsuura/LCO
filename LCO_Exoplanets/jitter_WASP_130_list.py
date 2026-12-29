#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 28 20:40:43 2025

WASP-130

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

### PATH ####

dir = os.path.join('/Users/mikako/work/data/LCO/',
        'Exoplanets/WASP_130/rawdata/')


import os
import sys
import shutil

#from MontagePy.main    import *
#from MontagePy.archive import *

#from IPython.display import Image

#file_names = glob.glob(dir+'ogg*.fits')

#os.system('ls -1 ' + dir + '*.fits > file_names')

#with open(dir + 'file_names', 'r') as f:
#    file_names = [line.rstrip('\n') for line in f.readlines()]

file_names = sorted(glob.glob(dir + '*.fits'))


header_layer = 0

hdu_list = {}
for i in range(len(file_names)):
    hdu_list[i] = fits.open(file_names[i])[header_layer]
    print(i, hdu_list[i].header['DATE-OBS'], 
             hdu_list[i].header['RA'], 
             hdu_list[i].header['DEC'], 
             hdu_list[i].header['EXPTIME'], 
             hdu_list[i].header['FILTER'])

