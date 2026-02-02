#
# POM makefile
#

#-----------------------------------------------------------------------
# Settings that depend on the system and the compiler
#-----------------------------------------------------------------------
# Set macros
CPP = cpp -P
#FC = mpif90
FC          = /home/opt/mpich3/bin/mpif90

LD = mpif90
CLEAN = rm
# Set libraries and include files
NETCDFINC = -I/opt/UCAR/pnetcdf/include
NETCDFLIB = -L/opt/UCAR/pnetcdf/lib
FFLAGS = -O3 -fp-model precise $(NETCDFINC) $(INCLUDES)
LIBS = $(NETCDFLIB) -lpnetcdf

#KTSIARAS
#LIBS       = -L../ecology -lecology
#INCLUDES   = -I../ecology/include -I../ecology/params -I./area/med


#-----------------------------------------------------------------------
# Set the executable
#-----------------------------------------------------------------------
BIN = ../pom.exe


#-----------------------------------------------------------------------
# Define source directory
#-----------------------------------------------------------------------
SRCDIR = pom

#-----------------------------------------------------------------------
# Define objects
#-----------------------------------------------------------------------
OBJS = parallel_mpi.o   \
       io_pnetcdf.o     \
       solver.o         \
       bounds_forcing.o \
       advance.o        \
       initialize.o     \
	add_subs.o	\
       pom.o
VPATH = $(SRCDIR)

#-----------------------------------------------------------------------
# Set implicit rules for compilation
#-----------------------------------------------------------------------
%.o: %.f90
	@echo
	$(FC) -c $(FFLAGS) $<

#-----------------------------------------------------------------------
# Set implicit rules for dependencies
#-----------------------------------------------------------------------
%.f: %.F90
	@echo
	$(CPP) $(FFLAGS) $< > $*.f90

#-----------------------------------------------------------------------
# Create the executable
#-----------------------------------------------------------------------
$(BIN): $(OBJS)
	@echo
	$(LD) $(FFLAGS) -o $(BIN) $(OBJS) $(LIBS)

#-----------------------------------------------------------------------
# Cleaning target
#-----------------------------------------------------------------------
clean:
	@rm -f *.o *.mod
