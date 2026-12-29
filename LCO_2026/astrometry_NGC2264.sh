#!/bin/tcsh
# Solve astrometry for raw compressed FITS files only, in NGC2264.
set path = ( $path /opt/homebrew/Cellar/astrometry-net/0.97_2/bin )
set base = "/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2264/reduced"

foreach dir ( $base/0p4m_* )
    if ( ! -d "$dir" ) continue
    echo "========================================"
    echo "Processing directory: $dir"
    foreach infile ( $dir/*.fits.fz )
        if ( ! -f "$infile" ) continue
        set stem = "$infile:r:r"
        set outfile = "${stem}_pos.fits"
        echo "Running solve-field on $infile"
        solve-field --overwrite --no-plots --dir "$dir" "$infile"
        if ( -e "${stem}.new" ) then
            mv -f "${stem}.new" "$outfile"
            echo "Created: $outfile"
        else
            echo "WARNING: solve-field failed for $infile"
        endif
        rm -f "${stem}.axy" "${stem}.corr" "${stem}.match" \
              "${stem}.rdls" "${stem}.solved" "${stem}.wcs" \
              "${stem}-indx.xyls" "${stem}.xyls"
    end
end
echo "All raw FITS files processed."
