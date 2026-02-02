import numpy as np
from netCDF4 import Dataset, date2num
import cftime
import datetime
import matplotlib.pyplot as plt

# Initialize necessary variables
im, jm = 431, 156  # Grid dimensions
total_time_steps = 36  # Total time steps (3 years worth of monthly data)
xleft, ybot, xs, ys = -7, 30.25, 0.1, 0.1  # Model grid settings

# Define the total number of data points per time step (for the surface layer)
points_per_time_step = im * jm

# Time setup: Monthly data from 2010 to 2012
start_year, end_year = 2010, 2012
start_date = np.datetime64(f'{start_year}-01')
end_date = np.datetime64(f'{end_year+1}-01')  # End at January 2013 to include December 2012
time_range = np.arange(start_date, end_date, np.timedelta64(1, 'M'))

# Define the slice you want to keep (last year of data, 2012 in this case)
time_slice_start = 24  # January 2012 (25th month)
time_slice_end = 36    # December 2012 (36th month)
time_steps = time_slice_end - time_slice_start

# Convert NumPy datetime64 to Python datetime objects for NetCDF
dates = [cftime.DatetimeGregorian(int(str(t)[:4]), int(str(t)[5:7]), 1) for t in time_range[time_slice_start:time_slice_end]]

# Define output file name and create NetCDF file
output_file = 'sample.nc'
ncfile = Dataset(output_file, 'w', format='NETCDF4')

# Create dimensions
time_dim = ncfile.createDimension('time', time_steps)  # Time dimension for the selected time slice
lat_dim = ncfile.createDimension('latitude', jm)  # Latitude dimension
lon_dim = ncfile.createDimension('longitude', im)  # Longitude dimension

# Create variables for dimensions
time_var = ncfile.createVariable('time', 'f8', ('time',))
lat_var = ncfile.createVariable('latitude', 'f4', ('latitude',))
lon_var = ncfile.createVariable('longitude', 'f4', ('longitude',))

# Adjust longitude range from 0-360 to -180 to 180
longitudes = np.linspace(xleft, xleft + (im - 1) * xs, im)
longitudes[longitudes > 180] -= 360  # Convert longitudes greater than 180 to the -180 to 180 range
latitudes = np.linspace(ybot, ybot + (jm - 1) * ys, jm)  # Linear space for latitude

# Debug: Print longitude values to check consistency
print("Longitude values (before any adjustments):")
print(longitudes)

lat_var[:] = latitudes
lon_var[:] = longitudes

# Set attributes for latitude and longitude variables
lat_var.units = 'degrees_north'
lat_var.long_name = 'Latitude'
lon_var.units = 'degrees_east'
lon_var.long_name = 'Longitude'

# Set time variable attributes
time_units = 'days since 2010-01-01 00:00:00'
time_var.units = time_units
time_var.calendar = 'gregorian'
time_var[:] = date2num(dates, units=time_units, calendar='gregorian')

# Define microplastic and macroplastic variables (metadata)
micro_vars = {
    "Micro1": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.3-0.4mm in Sea Water",
               "surface_concentration_of_microplastic_class1_in_sea_water", "item km-2"),
    "Micro2": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.4-0.6mm in Sea Water",
               "surface_concentration_of_microplastic_class2_in_sea_water", "item km-2"),
    "Micro3": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.6-1.5mm in Sea Water",
               "surface_concentration_of_microplastic_class3_in_sea_water", "item km-2"),
    "Micro4": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 1.5-2.5mm in Sea Water",
               "surface_concentration_of_microplastic_class4_in_sea_water", "item km-2"),
    "Micro5": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 2.5-5mm in Sea Water",
               "surface_concentration_of_microplastic_class5_in_sea_water", "item km-2"),
    "Micro6": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size >5mm in Sea Water",
               "surface_concentration_of_microplastic_class6_in_sea_water", "item km-2")
}

macro_vars = {
    "Macro1": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size 5-20mm in Sea Water",
               "surface_concentration_of_macroplastic_class1_in_sea_water", "item km-2"),
    "Macro2": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size 20-200mm in Sea Water",
               "surface_concentration_of_macroplastic_class2_in_sea_water", "item km-2"),
    "Macro3": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size >200mm in Sea Water",
               "surface_concentration_of_macroplastic_class3_in_sea_water", "item km-2"),
    "Macro4": ("Surface Concentration (integrated 0-30cm depth) of plastic bags in Sea Water",
               "surface_concentration_of_macroplastic_class4_in_sea_water", "item km-2"),
    "Macro5": ("Surface Concentration (integrated 0-30cm depth) of plastic bottles in Sea Water",
               "surface_concentration_of_macroplastic_class5_in_sea_water", "item km-2")
}

# Combine micro and macro variables to handle them together
all_vars = {**micro_vars, **macro_vars}

# Initialize dictionary to hold data for each variable for all time steps
all_data = {var_name: np.zeros((total_time_steps, jm, im), dtype=np.float32) for var_name in all_vars}

# Read data from binary file (big-endian format and only the first Z level)
with open('popAll2010_2012monthlyDep1med10_modFortran_Tamvas.bin', 'rb') as f:
    # Loop through each time step (read all data for 3 years)
    for t in range(total_time_steps):
        for short_name in all_vars:
           # if short_name not in ["Micro6"]:  # Exclude Micro6, check the sizes again
                # Skip 8 bytes after reading the data slice (equivalent to fseek(fid, 8, 'cof'))
                f.seek(8, 1)
                # Read the binary data for the current variable and time step
                time_step_data = np.fromfile(f, dtype='>f4', count=points_per_time_step)

                # Ensure that we have the correct number of points
                if time_step_data.size == points_per_time_step:
                    # Apply unit conversion and set zero/negative values to NaN
                    reshaped_data = time_step_data.reshape((jm, im)) 
                    # reshaped_data = time_step_data.reshape((jm, im)) * 1.e-6  # Convert units, instead of the line above
                    reshaped_data[reshaped_data < 0] = 0  # Set non-positive values to zero, IMPORTANT due to the flag -e-6 for shore 
                    all_data[short_name][t, :, :] = reshaped_data
                else:
                    print(f"Error: Data size mismatch at time step {t} for {short_name}. Expected {points_per_time_step}, got {time_step_data.size}")
                
    # After reading all time steps, now extract only the selected time slice and write them to the NetCDF file

    # Write microplastic data
    #for short_name in micro_vars:
    #    micro_data = all_data[short_name][time_slice_start:time_slice_end]
#
#        # Create variable in NetCDF file for microplastic data
#        var = ncfile.createVariable(short_name, 'f4', ('time', 'latitude', 'longitude'), zlib=True)
#        var.long_name, var.standard_name, var.units = micro_vars[short_name]
#        var[:, :, :] = micro_data

    # Now calculate MicroTot as the sum of Micro1 to Micro6 for the selected slice
    micro_tot_data = np.sum([all_data[short_name][time_slice_start:time_slice_end] for short_name in micro_vars], axis=0)

    # Create MicroplTot variable
    microtot_var = ncfile.createVariable('MicroplTot', 'f4', ('time', 'latitude', 'longitude'), zlib=True)
    microtot_var.long_name = "Total Surface (integrated 0-30cm depth) Concentration of Microplastic (>0.3mm) in Sea Water"
    microtot_var.standard_name = "surface_concentration_of_total_microplastic_in_sea_water"
    microtot_var.units = "item km-2"
    microtot_var[:, :, :] = micro_tot_data

    # Save macroplastic data but exclude Macro4 and Macro5
    #for short_name in macro_vars:
    #    if short_name not in ["Macro4", "Macro5"]:  # Exclude Macro4 and Macro5
    #        macro_data = all_data[short_name][time_slice_start:time_slice_end]
#
#            # Create variable in NetCDF file for macroplastic data
#            var = ncfile.createVariable(short_name, 'f4', ('time', 'latitude', 'longitude'), zlib=True)
#            var.long_name, var.standard_name, var.units = macro_vars[short_name]
#            var[:, :, :] = macro_data

# Add global attributes
ncfile.title = 'Sample NetCDF Data for Med Plastics (2012, MicroplTot only)'
ncfile.institution = 'MINDS'
ncfile.source = 'Simulated Data Plastic Poseidon'
ncfile.history = f'Created on {datetime.datetime.now()}'
ncfile.references = 'Technical specification document NECCTON'

# Close the NetCDF file
ncfile.close()
print("NetCDF file created successfully.")
# Generate a histogram of the values in the MicroplTot variable
# Flatten the data and remove NaNs before plotting
flattened_data = micro_tot_data.flatten()
flattened_data = flattened_data[~np.isnan(flattened_data)]  # Remove NaN values

plt.figure(figsize=(10, 6))
plt.hist(flattened_data, bins=50, edgecolor='black', log=True)  # Enable logarithmic y-axis
plt.xscale('log')  # Set x-axis to logarithmic scale
plt.yscale('log')  # Set y-axis to logarithmic scale
plt.title("Distribution of MicroplTot Values (Log Scale)")
plt.xlabel("Concentration (item km-2, log scale)")
plt.ylabel("Frequency (log scale)")
plt.grid(True, which="both", linestyle="--", linewidth=0.5)
plt.show()

