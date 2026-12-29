
funpack /Users/mikako/work/teaching/2025_ObsTech/LCO/data/M45/ip/*.fits.fz

convert 

/Users/mikako/work/teaching/2024_ObservingTechnique/LCO_2024/LCO/M45_archive_BV/V_long

 wcsmosaic
  M45*.sdf
  M45_Vlong_A.sdf
  [-3064,-6061]
  [3094,2042]
  test.sdf

  funpack *.fits.fz
  ;https://starlink.eao.hawaii.edu/docs/sun55.htx/sun55se2.html#x3-50001
convert

ls -1 *fits > list

fits2ndf  elp0m473-sq46-20251220-0115-e00.fits  ip_img1.sdf
fits2ndf  elp0m473-sq46-20251220-0115-e91.fits  ip_img2.sdf
fits2ndf  elp0m473-sq46-20251220-0116-e00.fits  ip_img3.sdf
fits2ndf  elp0m473-sq46-20251220-0116-e91.fits  ip_img4.sdf
fits2ndf  elp0m473-sq46-20251220-0117-e00.fits  ip_img5.sdf
fits2ndf  elp0m473-sq46-20251220-0117-e91.fits  ip_img6.sdf
fits2ndf  elp0m473-sq46-20251220-0118-e00.fits  ip_img7.sdf
fits2ndf  elp0m473-sq46-20251220-0118-e91.fits  ip_img8.sdf
fits2ndf  elp0m473-sq46-20251220-0119-e00.fits  ip_img9.sdf
fits2ndf  elp0m473-sq46-20251220-0119-e91.fits  ip_img10.sdf
fits2ndf  elp0m473-sq46-20251220-0120-e00.fits  ip_img11.sdf
fits2ndf  elp0m473-sq46-20251220-0120-e91.fits  ip_img12.sdf
fits2ndf  elp0m473-sq46-20251220-0121-e00.fits  ip_img13.sdf
fits2ndf  elp0m473-sq46-20251220-0121-e91.fits  ip_img14.sdf
fits2ndf  elp0m473-sq46-20251220-0122-e00.fits  ip_img15.sdf
fits2ndf  elp0m473-sq46-20251220-0122-e91.fits  ip_img16.sdf
fits2ndf  elp0m473-sq46-20251220-0123-e00.fits  ip_img17.sdf
fits2ndf  elp0m473-sq46-20251220-0123-e91.fits  ip_img18.sdf


kappa

 wcsmosaic
  ip_*.sdf
  ip_img1.sdf

  ip_stacked.sdf
