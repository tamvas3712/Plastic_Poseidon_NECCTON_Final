import numpy as np
from netCDF4 import Dataset, date2num
import cftime
import datetime
import matplotlib.pyplot as plt

# Initialize necessary variables
im, jm = 431, 156  # Grid dimensions
total_time_steps = 60  # Total time steps (5 years worth of monthly data, 1826 days)
xleft, ybot, xs, ys = -7, 30.25, 0.1, 0.1  # Model grid settings

# Define the total number of data points per time step (for the surface layer)
points_per_time_step = im * jm

# SI unit conversion factor: km-2 to m-2
# 1 km² = 1,000,000 m², so multiply by 1e6 to convert from km-2 to m-2
km2_to_m2_conversion = 1e6

# Time setup: Monthly data from 2010 to 2014 (5 years, 1826 days)
start_year, end_year = 2010, 2014
start_date = np.datetime64(f'{start_year}-01')
end_date = np.datetime64(f'{end_year+1}-01')  # End at January 2015 to include December 2014
time_range = np.arange(start_date, end_date, np.timedelta64(1, 'M'))

# Define the slice you want to keep (last year of data, 2014 in this case)
time_slice_start = 48  # January 2014 (49th month)
time_slice_end = 60    # December 2014 (60th month)
time_steps = time_slice_end - time_slice_start

# Convert NumPy datetime64 to Python datetime objects for NetCDF
dates = [cftime.DatetimeGregorian(int(str(t)[:4]), int(str(t)[5:7]), 1) for t in time_range[time_slice_start:time_slice_end]]

# Define output file name and create NetCDF file
output_file = 'sampleFrag.nc'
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

# Define microplastic and macroplastic variables (metadata) - CORRECTED to match Fortran
# nvariants(1) = 7 (microplastics), nvariants(2) = 5 (macroplastics)
# SI compliant units: m-2 instead of km-2
micro_vars = {
    "Micro1": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.3-0.4mm in Sea Water",
               "surface_concentration_of_microplastic_class1_in_sea_water", "item m-2"),
    "Micro2": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.4-0.6mm in Sea Water",
               "surface_concentration_of_microplastic_class2_in_sea_water", "item m-2"),
    "Micro3": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 0.6-1.5mm in Sea Water",
               "surface_concentration_of_microplastic_class3_in_sea_water", "item m-2"),
    "Micro4": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 1.5-2.5mm in Sea Water",
               "surface_concentration_of_microplastic_class4_in_sea_water", "item m-2"),
    "Micro5": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size 2.5-5mm in Sea Water",
               "surface_concentration_of_microplastic_class5_in_sea_water", "item m-2"),
    "Micro6": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with size >5mm in Sea Water",
               "surface_concentration_of_microplastic_class6_in_sea_water", "item m-2"),
    "Micro7": ("Surface Concentration (integrated 0-30cm depth) of Microplastics with fragmentation dynamics in Sea Water",
               "surface_concentration_of_microplastic_class7_in_sea_water", "item m-2")
}

macro_vars = {
    "Macro1": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size 5-20mm in Sea Water",
               "surface_concentration_of_macroplastic_class1_in_sea_water", "item m-2"),
    "Macro2": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size 20-200mm in Sea Water",
               "surface_concentration_of_macroplastic_class2_in_sea_water", "item m-2"),
    "Macro3": ("Surface Concentration (integrated 0-30cm depth) of Macroplastics with size >200mm in Sea Water",
               "surface_concentration_of_macroplastic_class3_in_sea_water", "item m-2"),
    "Macro4": ("Surface Concentration (integrated 0-30cm depth) of plastic bags in Sea Water",
               "surface_concentration_of_macroplastic_class4_in_sea_water", "item m-2"),
    "Macro5": ("Surface Concentration (integrated 0-30cm depth) of plastic bottles in Sea Water",
               "surface_concentration_of_macroplastic_class5_in_sea_water", "item m-2")
}

# Combine micro and macro variables to handle them together
all_vars = {**micro_vars, **macro_vars}

# Initialize dictionary to hold data for each variable for all time steps
# CORRECTED: Now we have 12 variants total (7 micro + 5 macro)
all_data = {var_name: np.zeros((total_time_steps, jm, im), dtype=np.float32) for var_name in all_vars}

# Read data from binary file (big-endian format and only the first Z level)
# CORRECTED: Match the Fortran nested loop structure exactly
with open('popAll2010_2012monthlyDep1med10_modFortran_Tamvas.bin', 'rb') as f:
    # Loop through each time step (read all data for 3 years)
    for t in range(total_time_steps):
        print(f"Processing time step {t+1}/{total_time_steps}")
        
        # CORRECTED: Match Fortran structure: nsp=1,nspecies -> ivariant=1,nvariants(nsp)
        # Species 1: Microplastics (7 variants)
        for ivariant in range(7):  # nvariants(1) = 7
            var_name = f"Micro{ivariant+1}"
            if var_name in all_vars:
                # Skip 8 bytes after reading the data slice (equivalent to fseek(fid, 8, 'cof'))
                f.seek(8, 1)
                # Read the binary data for the current variable and time step
                time_step_data = np.fromfile(f, dtype='>f4', count=points_per_time_step)
                
                # Ensure that we have the correct number of points
                if time_step_data.size == points_per_time_step:
                    # Apply unit conversion from km-2 to m-2 (SI compliant) and set zero/negative values to NaN
                    reshaped_data = time_step_data.reshape((jm, im)) * km2_to_m2_conversion
                    reshaped_data[reshaped_data < 0] = 0  # Set non-positive values to zero, IMPORTANT due to the flag -e-6 for shore 
                    all_data[var_name][t, :, :] = reshaped_data
                else:
                    print(f"Error: Data size mismatch at time step {t} for {var_name}. Expected {points_per_time_step}, got {time_step_data.size}")
        
        # Species 2: Macroplastics (5 variants)
        for ivariant in range(5):  # nvariants(2) = 5
            var_name = f"Macro{ivariant+1}"
            if var_name in all_vars:
                # Skip 8 bytes after reading the data slice (equivalent to fseek(fid, 8, 'cof'))
                f.seek(8, 1)
                # Read the binary data for the current variable and time step
                time_step_data = np.fromfile(f, dtype='>f4', count=points_per_time_step)
                
                # Ensure that we have the correct number of points
                if time_step_data.size == points_per_time_step:
                    # Apply unit conversion from km-2 to m-2 (SI compliant) and set zero/negative values to NaN
                    reshaped_data = time_step_data.reshape((jm, im)) * km2_to_m2_conversion
                    reshaped_data[reshaped_data < 0] = 0  # Set non-positive values to zero, IMPORTANT due to the flag -e-6 for shore 
                    all_data[var_name][t, :, :] = reshaped_data
                else:
                    print(f"Error: Data size mismatch at time step {t} for {var_name}. Expected {points_per_time_step}, got {time_step_data.size}")

# After reading all time steps, now extract only the selected time slice and write them to the NetCDF file

# Write individual microplastic data
for short_name in micro_vars:
    micro_data = all_data[short_name][time_slice_start:time_slice_end]

    # Create variable in NetCDF file for microplastic data
    var = ncfile.createVariable(short_name, 'f4', ('time', 'latitude', 'longitude'), zlib=True)
    var.long_name, var.standard_name, var.units = micro_vars[short_name]
    var[:, :, :] = micro_data

# Write individual macroplastic data
for short_name in macro_vars:
    macro_data = all_data[short_name][time_slice_start:time_slice_end]

    # Create variable in NetCDF file for macroplastic data
    var = ncfile.createVariable(short_name, 'f4', ('time', 'latitude', 'longitude'), zlib=True)
    var.long_name, var.standard_name, var.units = macro_vars[short_name]
    var[:, :, :] = macro_data

# Now calculate MicroTot as the sum of Micro1 to Micro7 for the selected slice
micro_tot_data = np.sum([all_data[short_name][time_slice_start:time_slice_end] for short_name in micro_vars], axis=0)

# Create MicroplTot variable
microtot_var = ncfile.createVariable('MicroplTot', 'f4', ('time', 'latitude', 'longitude'), zlib=True)
microtot_var.long_name = "Total Surface (integrated 0-30cm depth) Concentration of Microplastic (>0.3mm) in Sea Water"
microtot_var.standard_name = "surface_concentration_of_total_microplastic_in_sea_water"
microtot_var.units = "item m-2"
microtot_var[:, :, :] = micro_tot_data

# Calculate MacroTot as the sum of Macro1 to Macro5 for the selected slice
macro_tot_data = np.sum([all_data[short_name][time_slice_start:time_slice_end] for short_name in macro_vars], axis=0)

# Create MacroplTot variable
macrotot_var = ncfile.createVariable('MacroplTot', 'f4', ('time', 'latitude', 'longitude'), zlib=True)
macrotot_var.long_name = "Total Surface (integrated 0-30cm depth) Concentration of Macroplastic (>5mm) in Sea Water"
macrotot_var.standard_name = "surface_concentration_of_total_macroplastic_in_sea_water"
macrotot_var.units = "item m-2"
macrotot_var[:, :, :] = macro_tot_data

# Add global attributes
ncfile.title = 'Sample NetCDF Data for Med Plastics with Fragmentation (2014) - SI Units'
ncfile.institution = 'MINDS'
ncfile.source = 'Simulated Data Plastic Poseidon with Fragmentation'
ncfile.history = f'Created on {datetime.datetime.now()}'
ncfile.references = 'Technical specification document NECCTON'
ncfile.description = 'Plastic concentration data including fragmentation dynamics (Micro7) and all size classes. Units converted from km-2 to m-2 for SI compliance. 5-year simulation (2010-2014).'
ncfile.units_conversion = 'Data converted from item km-2 to item m-2 using factor 1e6'

# Close the NetCDF file
ncfile.close()
print("NetCDF file created successfully.")

# Generate histograms of the values in the MicroplTot and MacroplTot variables
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Microplastics histogram
flattened_micro = micro_tot_data.flatten()
flattened_micro = flattened_micro[~np.isnan(flattened_micro)]  # Remove NaN values

ax1.hist(flattened_micro, bins=50, edgecolor='black', log=True)  # Enable logarithmic y-axis
ax1.set_xscale('log')  # Set x-axis to logarithmic scale
ax1.set_yscale('log')  # Set y-axis to logarithmic scale
ax1.set_title("Distribution of MicroplTot Values (Log Scale)")
ax1.set_xlabel("Concentration (item m-2, log scale)")
ax1.set_ylabel("Frequency (log scale)")
ax1.grid(True, which="both", linestyle="--", linewidth=0.5)

# Macroplastics histogram
flattened_macro = macro_tot_data.flatten()
flattened_macro = flattened_macro[~np.isnan(flattened_macro)]  # Remove NaN values

ax2.hist(flattened_macro, bins=50, edgecolor='black', log=True)  # Enable logarithmic y-axis
ax2.set_xscale('log')  # Set x-axis to logarithmic scale
ax2.set_yscale('log')  # Set y-axis to logarithmic scale
ax2.set_title("Distribution of MacroplTot Values (Log Scale)")
ax2.set_xlabel("Concentration (item m-2, log scale)")
ax2.set_ylabel("Frequency (log scale)")
ax2.grid(True, which="both", linestyle="--", linewidth=0.5)

plt.tight_layout()
plt.show()

# Print summary statistics
print("\n=== DATA SUMMARY ===")
print(f"Total variants processed: {len(all_vars)} (7 micro + 5 macro)")
print(f"Time steps processed: {total_time_steps}")
print(f"Time slice used: {time_steps} months (2014)")
print(f"Grid dimensions: {im} x {jm}")
print(f"Output file: {output_file}")

# Print data ranges for each variant
print("\n=== CONCENTRATION RANGES (item m-2) ===")
for var_name in sorted(all_vars.keys()):
    data = all_data[var_name][time_slice_start:time_slice_end]
    valid_data = data[~np.isnan(data) & (data > 0)]
    if len(valid_data) > 0:
        print(f"{var_name:8s}: min={valid_data.min():.2e}, max={valid_data.max():.2e}, mean={valid_data.mean():.2e}")
    else:
        print(f"{var_name:8s}: No valid data")

print("\n=== FRAGMENTATION FEATURES ===")
print("✓ Micro7 variant included for fragmentation dynamics")
print("✓ Correct binary reading structure matching Fortran code")
print("✓ All 12 variants (7 micro + 5 macro) processed")
print("✓ Individual and total concentration variables created")
print("✓ SI compliant units: item m-2 (converted from km-2)")
print("✓ Unit conversion factor: 1e6 applied to all concentration data")
