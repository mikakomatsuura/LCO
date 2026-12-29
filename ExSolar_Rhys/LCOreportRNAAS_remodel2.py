#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug  3 09:49:33 2026

@author: mikako
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from datetime import datetime

#!pip install pytransit
from pytransit import QuadraticModel
from scipy.optimize import curve_fit


col_names = ['Index', 'Xpos', 'ypos', 'Count', 'counterr', 'Sky', 'Signal', 'code', 'Major', 'eccen', 'Angle', 'Shape', 'Type']
data = pd.read_csv('exoplanetdata.txt', sep = r'\s+', comment = '#', names = col_names)

t_star = data.iloc[0::7].reset_index(drop = True)
cal1 = data.iloc[1::7].reset_index(drop = True)
cal2 = data.iloc[2::7].reset_index(drop = True)
cal3 = data.iloc[3::7].reset_index(drop = True)
cal4 = data.iloc[4::7].reset_index(drop = True)
cal5 = data.iloc[5::7].reset_index(drop = True)
cal6 = data.iloc[6::7].reset_index(drop = True)


date_times = [ '02:00:15.227', '02:01:18.141',  '02:02:29.269' , '02:03:32.090' ,  '02:04:43.690' ,'02:05:46.500' ,  '02:06:58.577' , '02:08:01.389' ,   '02:09:12.463' , '02:10:15.276' ,  '02:11:27.216'   ,'02:12:30.126' ,'02:13:41.188' ,  '02:14:43.905' ,'02:15:55.365' , '02:16:58.185'  ,   '02:18:09.050'  ,'02:19:11.764' ,  '02:20:23.022',  '02:21:25.849' ,  '02:22:37.403', '02:23:40.320' , '02:24:56.433' , '02:25:58.758', '02:27:08.926' ,  '02:28:11.852'  ,  '02:29:23.935'  , '02:30:26.842'  , '02:31:37.750'  , '02:32:40.680' ,'02:33:52.457',  '02:34:55.362'  , '02:36:12.806' ,'02:37:15.718' ,'02:38:26.939' ,  '02:39:29.844' ,  '02:40:41.802' , '02:41:44.717' , '02:42:56.723' , '02:43:59.632' ,  '02:45:11.803' , '02:46:14.444',  '02:47:25.799'  , '02:48:28.728' ,  '02:49:40.096'  , '02:50:43.015' , '02:51:53.979'  ,'02:52:56.901'  ,'02:54:13.407' ,'02:55:16.314',  '02:56:26.862' ,  '02:57:29.893'  ,'02:58:41.759',  '02:59:44.685' ,  '03:00:56.592' , '03:01:59.498' , '03:03:13.297' , '03:04:16.211' ,  '03:05:27.776'  , '03:06:30.581' , '03:07:41.843' ,  '03:08:44.763' ,  '03:09:57.840' , '03:11:00.759'  ,'03:12:13.458' ,'03:13:16.374' , '03:14:28.334' ,   '03:15:31.252' , '03:16:43.207' , '03:17:46.135' ,  '03:18:57.275'  ,  '03:20:00.086' ,  '03:21:11.753' ,   '03:22:14.077' ,  '03:23:24.983' ,'03:24:27.887' , '03:25:40.057'  ,  '03:26:42.956'  ,  '03:27:53.925' ,  '03:28:56.821' ,   '03:30:08.475' ,  '03:31:11.382' , '03:32:23.322' ,    '03:33:26.149'  , '03:34:37.202' ,   '03:35:39.815'  ,'03:36:53.919'   ,   '03:37:56.419' ,  '03:39:07.964'  , '03:40:10.463', '03:41:23.823'  ,'03:42:26.322'  ,  '03:43:38.172',    '03:44:40.476', '03:45:53.856', '03:46:56.776'  , '03:48:08.823'   ,   '03:49:11.590' ,'03:50:24.087'   , '03:51:26.596' , '03:52:37.891' , '03:53:40.706'  , '03:54:54.172' , '03:55:56.976' , '03:57:09.143'  , '03:58:11.963' , '03:59:23.193' , '04:00:25.800' ,'04:01:37.584' , '04:02:40.218' ,'04:03:51.980'  , '04:04:54.809', '04:06:05.902'  ,'04:07:08.626',   '04:08:20.390'   , '04:09:23.197' ,  '04:10:37.289'  ,  '04:11:40.113'  ,  '04:12:52.212'   ,  '04:13:55.141'  ,    '04:15:06.428',   '04:16:09.239' ,   '04:17:20.479'  ,  '04:18:23.294',     '04:19:35.269'  ,  '04:20:38.077'  ,   '04:21:49.288'   ,  '04:22:52.101',   '04:24:03.852'   ,'04:25:06.696' , '04:26:17.942'   ,'04:27:20.417' ,  '04:28:31.081' ,  '04:29:33.585' , '04:30:44.448'  , '04:31:47.160'  , '04:32:58.928'  , '04:34:01.742'  , '04:35:13.189'  ,   '04:36:15.907' ,   '04:37:27.368' ,   '04:38:29.873'  ,   '04:39:40.719',
'04:40:43.215' ,'04:41:54.274','04:42:56.673'  ,'04:44:07.629','04:45:09.939'  ,'04:46:21.310'  ,'04:47:23.747' ,'04:48:34.996'  ,'04:49:37.791'  ,'04:50:49.271'  ,'04:51:52.101' ,'04:53:03.155',  '04:54:05.975'  ,'04:55:17.824'  ,'04:56:20.657'  ,'04:57:31.682'  ,'04:58:34.615'  ,'04:59:46.019' , '05:00:48.931'  ,'05:01:59.966'  ,'05:03:02.783'  ,'05:04:15.359','05:05:18.162' ,'05:06:30.260','05:07:33.065' ,'05:08:44.827' ,'05:09:47.633' ,'05:10:59.199','05:12:02.023','05:13:13.907' ,'05:14:16.828','05:15:27.786','05:16:30.624','05:17:45.702' ,'05:18:48.512' ,'05:20:00.246' ,'05:21:03.063' ,'05:22:14.432','05:23:17.241','05:24:29.005' ,'05:25:31.801' ,'05:26:43.448'    ,'05:27:46.252','05:28:58.414','05:30:01.332','05:31:13.109' ,'05:32:15.926' , "5:33:27.0","5:34:30.303","5:35:41.854", "5:36:44.468", " 5:37:55.342", "5:38:57.835", "5:40:10.014"," 5:41:12.826","5:42:24.287","5:43:27.097","5:44:38.780","5:45:41.594","5:46:52.855", "5:47:55.673", "5:49:06.981","5:50:09.816","5:51:21.593", "5:52:24.482", "5:53:36.535","5:54:39.345","5:55:50.892","5:56:53.7", "5:58:05.564", "5:59:08.378", "6:00:20.945", "6:01:23.741", "6:02:34.521", "6:03:37.339", "6:04:49.09", "6:05:52.03", "6:07:04.093","6:08:07.310", "6:09:19.360", "6:10:22.176", "6:11:33.52", "6:12:36.463", "6:13:47.816", "6:14:50.137", "6:16:01.654", "6:17:04.256","6:18:15.612", "6:19:17.934", "6:20:30.014","6:21:32.409", "6:22:44.405", "6:23:46.719", "6:24:58.366", "6:26:01.177", "6:27:12.846", "6:28:15.659", "6:29:27.326", "6:30:30.244", "6:31:41.489", "6:32:44.402", "6:33:56.156", "6:34:58.963", "6:36:10.220", "6:37:12.839","6:38:27.236", "6:39:30.150", "6:40:42.009", "6:41:44.895", "6:42:56.654", "6:43:59.559", "6:45:11.149", "6:46:13.938", "6:47:25.620","6:48:28.535"]

def datetimes_to_elapsed_seconds(date_times):
  fmt = "%H:%M:%S.%f"
  datetimes = [datetime.strptime(dt.strip(), fmt) for dt in date_times]
  t0 = datetimes[0]
  t = [(dt - t0).total_seconds() for dt in datetimes]
  return t


t = np.array(datetimes_to_elapsed_seconds(date_times))


cal_list = [cal1, cal2, cal3, cal4, cal5, cal6]

cal_avg = sum(cal['Count'] for cal in cal_list)
cal_avg_err = np.sqrt(sum((cal['counterr']) ** 2 for cal in cal_list))

f_avg = t_star['Count'] / cal_avg

norm_f = np.mean(f_avg[:80])
y_obs = f_avg / norm_f

f_avg_err = f_avg * np.sqrt(((t_star['counterr'] / t_star['Count']) ** 2) + ((cal_avg_err / cal_avg) ** 2))
y_obs_err = f_avg_err / norm_f

t0_g = 11100

t_norm = t - t0_g

#####

R_sun = 6.96e8
R_star = 1.103 * R_sun
R_ste = 0.036 * R_sun
M_sol = 2e30

Rj = 6.991e7

M_star = 1.048 * M_sol
M_ste = 0.031 * M_sol

P_days = 3.33
P_sec = P_days * 24 * 3600

#using placeholders for u (limb darkening coefficients) as I'm not sure

u_1 = 0.1
u_2 = 0.2


#####

tm = QuadraticModel()

tm.set_data(t_norm)

def pytransit(t_array, k, a, inc, t0, bl, sl):

  flux_mod = tm.evaluate(k, [u_1, u_2], t0, P_sec, a, inc)

  trend = bl + sl * t_array

  return flux_mod * trend


#####

import matplotlib.gridspec as gp

p0 = [0.125, 10.33, 1.55, 0.0, 1.0, 0.0]

try:
    popt, pcov = curve_fit(pytransit, t_norm, y_obs, p0, y_obs_err)

    k_f, a_f, inc_f, t0_f, bl_f, sl_f = popt

    perr = np.sqrt(np.diag(pcov))

    Rp = k_f * R_star
    Rp_j = Rp / Rj

    Rp_jerr = Rp_j * np.sqrt((perr[0] / k_f) ** 2 + (R_ste / R_star) ** 2)

    print(f"Fitted Radius Ratio (Rp/R_*): {k_f:.3f} ± {perr[0]:.3f}")
    print(f"Final Planetary Radius: {Rp_j:.3f} ± {Rp_jerr:.3f} R_J")

    trend = bl_f + sl_f * t_norm
    y_detrended = y_obs / trend

    y_model_data = pytransit_fit(t_norm, k_f, a_f, inc_f, t0_f, 1.0, 0.0)
    residuals = y_detrended - y_model_data

    x_min, x_max = int(np.min(t_norm)), int(np.max(t_norm))
    key_times = [x_min, -3000, 0, 3000, x_max]

    fig = plt.figure(figsize = (10, 8))
    grid = gp.GridSpec(2, 1, height_ratios = [3, 1], hspace = 0.06)

    ax_main = plt.subplot(grid[0])
    ax_main.errorbar(t_norm, y_detrended, yerr = y_obs_err / trend, fmt = 'k.', alpha = 0.3, capsize = 2, label  = 'Data')
    ax_main.plot(t_norm, y_model_data, 'k-', lw = 2.5, label = 'PyTransit Fit')
    ax_main.set_title('Normalised Light Curve of HAT-P-43b')
    ax_main.set_ylabel('Relative Flux')
    ax_main.set_ylim(0.97, 1.02)
    ax_main.set_xlim(x_min, x_max)
    ax_main.legend(loc='lower left')

    ax_res = plt.subplot(grid[1])
    ax_res.errorbar(t_norm, residuals, yerr = y_obs_err / trend, fmt = 'k.', alpha = 0.3, capsize = 2)
    ax_res.axhline(0, color = 'k', linestyle = '--')
    ax_res.set_ylabel('Resid')
    ax_res.set_xlabel('Time from Mid-Transit (s)')
    ax_res.set_ylim(-0.015, 0.015)
    ax_res.set_xlim(x_min, x_max)

    ax_main.set_xticks(key_times)
    ax_main.set_xticklabels([])
    ax_res.set_xticks(key_times)
    ax_res.set_xticklabels([f"{int(tk)}" for tk in key_times])

    plt.savefig('hat-p-43_pytransit.png')
    plt.show()

except Exception as e:
    print(f"Fit Failed: {e}")

####    
