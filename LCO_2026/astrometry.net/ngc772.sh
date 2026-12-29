#/bin/bash
#
# calling sequence
# ./rc3.sh apikey > ./script
# bash ./script

for file in $(ls ~/work/teaching/2026_ObsTech/LCO/data/NGC772/reduced/2m_gp_2024_combined/coj*fits)
do
    cmd="python ./client.py --apikey $1 --upload $file"
    echo $cmd
done
