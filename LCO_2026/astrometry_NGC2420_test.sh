
set path = ( $path /opt/homebrew/Cellar/astrometry-net/0.97_2/bin )


solve-field /Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced/0p4m_B_2024-03-23_sq30/stacked_image_sigma_clipped.fits
mv stacked_image_sigma_clipped.new stacked_image_sigma_clipped_pos.fits

solve-field /Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced/0p4m_B_2024-03-23_sq30/stacked_image_median.fits
mv stacked_image_median.new stacked_image_median_pos.fits


\rm *-indx.png *-indx.xyls *-ngc.png *-objs.png *.axy *.corr *.match *.rdls *.solved *.wcs

/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced

0p4m_B_2024-03-23_sq30
0p4m_B_2025-08-31_sq40
0p4m_V_2024-03-23_sq30
0p4m_V_2025-08-31_sq40
0p4m_rp_2023-04-04_kb27
0p4m_rp_2024-03-23_sq30
0p4m_rp_2025-08-31_sq40

stacked_image_sigma_clipped.fits
stacked_image_median.fits
