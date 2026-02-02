set -x

mkdir ../bin/
rm ../bin/pom.exe
rm ../bin/pomibm.exe
rm ../bin/prepare_netcdfPOM*
rm ../bin/write_netcdfPOM*
rm ../bin/pre_meteo_posII

cd ../srcpom_MPIeco/ecology
rm libecology.a
make clean -f Makefile_med
make -f Makefile_med
cd ..
make clean -f Makefile_eco
make -f Makefile_eco
make clean -f Makefile_eco
cd ../srcpom_MPIplastic/
cp pomFrag.h pom.h
cd ibm/
rm libibm.a
make clean -f Makefile_medplasticFrag
make -f Makefile_medplasticFrag
cd ..
make clean -f Makefile_plasticFrag
make -f Makefile_plasticFrag
make clean -f Makefile_plasticFrag

cd ../prepare/
./ifc_compHyd
./ifc_pre_meteo

cd ../prepNetcdfplastic/
cp ../srcpom_MPIplastic/ibm/include/*Frag* .
./compilePlasticFrag
./ifc_ibmFrag
cd ..
echo "done compiling, Fragmentation version"

cp srcpom_MPIeco/pom.nml bin/
cp srcpom_MPIplastic/pomibm.nml bin/
cp srcpom_MPIplastic/ibm/include/ibmFrag.dat data/

echo "done copying settings files and linking"

chmod +775 *  #to be able to work in a cross-user accessible build, comment out if otherwise

cd scripts/

