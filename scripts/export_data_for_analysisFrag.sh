cd ..
cd data/HindPlastic31/FISHOUT/
ls FISH*>listdays
cd ../../../prepNetcdfplastic/
rm readIBM
./ifc_ibmFrag
./readIBM
echo "done, look for popAll*seas*.bin , *Valida*.dat files in prepNetcdf*/"

