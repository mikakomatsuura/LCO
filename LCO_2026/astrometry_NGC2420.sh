#!/bin/tcsh

# Add Astrometry.net to PATH
set path = ( $path /opt/homebrew/Cellar/astrometry-net/0.97_2/bin )


set base = "/Users/mikako/work/teaching/2026_ObsTech/LCO/data/NGC2420/reduced"

# Loop over all subdirectories
foreach dir ( $base/0p4m_* )

    if ( ! -d "$dir" ) continue

    echo "========================================"
    echo "Processing directory: $dir"
    echo "========================================"

    # Process both stacked images
    foreach name ( stacked_image_sigma_clipped stacked_image_median )

        set infile = "$dir/$name.fits"
        set outfile = "$dir/${name}_pos.fits"

        if ( ! -e "$infile" ) then
            echo "File not found: $infile"
            continue
        endif

        echo "Running solve-field on $infile"

        # Run astrometry.net
        solve-field --overwrite --dir "$dir" "$infile"

        # Rename the solved FITS image
        if ( -e "$dir/$name.new" ) then
            mv "$dir/$name.new" "$outfile"
            echo "Created: $outfile"
        else
            echo "WARNING: solve-field failed for $infile"
        endif

        # Remove intermediate files for this image
        rm -f "$dir/$name-indx.png" \
              "$dir/$name-indx.xyls" \
              "$dir/$name-ngc.png" \
              "$dir/$name-objs.png" \
              "$dir/$name.axy" \
              "$dir/$name.corr" \
              "$dir/$name.match" \
              "$dir/$name.rdls" \
              "$dir/$name.solved" \
              "$dir/$name.wcs"

    end

end

echo "========================================"
echo "All directories processed."
echo "========================================"
