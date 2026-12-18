# Computes the median and the strandard deviation values of the variables of each bin of the grid, R-phi

import numpy as np
import pynbody
import astropy
import astropy.units as u
import time

# —————————Input values for the function—————————————————
snaps = [f"{i:4}" for i in range(1000, 2601)]  # first and last+1 snapshot values
path_sim =  ' ' # introduce path to where the simulation is stored, end with /
path_values = ' ' # define the path where the values are going to be save, end with /
variables = 11  # number of variables we are computing
Rmax = 20.  # maximum radius to make the grid
Rmin = 0.  # minimum radius to make the grid
dr = 0.25 # radial step size
dphi = 5*np.pi/180.  # angular step size, from degrees to radians
graus = np.arange(-np.pi+dphi/2.,np.pi, dphi)  # array of angular values for the bins
radi=np.arange(Rmin+dr/2.,Rmax, dr) # array of radial values for the bins


#—————————————Functions————————————————————————
def rot(phi,X,Y):
    """General rotation of coordinate system by an angle phi"""
    s=np.sin(phi)
    c=np.cos(phi)
    
    X2=X*c-Y*s
    Y2=X*s+Y*c

    return X2,Y2

def cart2cyl(X,Y,Z,VX,VY,VZ):
    """From cartesian to cylindric coordinates"""
    phi=np.arctan2(-Y,-X)
    R=np.sqrt(X*X+Y*Y)

    VR,Vphi=rot(-(np.pi+phi),VX,VY)

    return R,phi,Z,VR,Vphi,VZ # Z and VZ remain the same


def compute_variables_R_phi_N(snaps, path_sim, path_values, variables, Rmax, Rmin, dr, dphi, graus, radi):
    """
    Computes the median values of the variables of each bin of the grid, R-phi.
    Computes the overdensity using # stars in the bin/# stars in the same R - 1.
        snaps: list with names of time for the file simulations
        path_sim: path to the simulation
        path_vlues: path to where the values are stored
        variables: number of total variables
        Rmax: maximum radius to make the grid
        Rmin: minimum radius to make the grid
        dr: radial step size
        dphi: angular step size
        graus: array of angular values for the bins
        radi: array of radial values for the bins
    """
    num_year = len(snaps)  # number of files/years
    
    # Empty lists to save values
    variable_values = np.empty((variables, num_year, len(radi), len(graus)))  # to save the median values

   
    # Loop for all the times in the simulation
    for t, snap in enumerate(snaps):
        #start = time.time()  # starting time counter
        year = int(snap)*0.005 # transformation of the snap str into the year in Gyr
        print(f"Processing snap= {snap},  Processing year= {year:.3f} Gyr")
        
        # Read the simulation file and store it in data
        data = pynbody.load(path_sim+f'run739HF.0{snap}.gz')
        
        # Centre coordinates by angular momentum:
        pynbody.analysis.angmom.faceon(data)
        
        # Convert data from all columns to physical units:
        data.physical_units()

        # Change time units manually (do not change the order! [must be 1st tform and 2nd age]):
        data.s['tform'].convert_units('Gyr')
        data.s['age'].convert_units('Gyr')
                
        # Convert cartesian to cylindircal coordinates with cyl2cart
        data['r'], data['coord_phi'],data['z'],data['vr'], data['vphi'], data['vz'] = cart2cyl(data['x'], data['y'], data['z'], data['vx'], data['vy'], data['vz'])
        # Change sign of phi and Vphi to make it positive in the direction of rotation
        data['coord_phi'] = -1.*data['coord_phi']
        data['vphi'] = -1.*data['vphi']
    
        # Filter particles within radius Rmax
        ind = data['r']<(Rmax+dr/2.)
        data = data[ind]
    
        # Loop through angular bins (graus) and radial bins (radi)
        for i, r_bin in enumerate(radi):  # j: index and r_bin: value
            df1 = data[(data['r'] < (r_bin + dr/2.)) & (data['r'] > (r_bin - dr/2.))]
            N_stars_R = len(df1.s)
            
            if N_stars_R > (360./5.)*10:
                sigmaZ_phi_bins = []
                sigmaVR_phi_bins = []
                sigmaVphi_phi_bins = []
                sigmaVZ_phi_bins = []
                sigmaage_phi_bins = []
                sigmametallicity_phi_bins = []
                for phi_bin in graus:  # !!i: index and phi_bin: value
                    dfphi = df1[(df1['coord_phi'] < (phi_bin + dphi/2.)) & (df1['coord_phi'] > (phi_bin - dphi/2.))]
                    if len(dfphi.s) > 0:
                        sigmaZ_phi_bins.append(np.std(dfphi.s['z']))
                        sigmaVR_phi_bins.append(np.std(dfphi.s['vr']))
                        sigmaVphi_phi_bins.append(np.std(dfphi.s['vphi']))
                        sigmaVZ_phi_bins.append(np.std(dfphi.s['vz']))
                        sigmaage_phi_bins.append(np.std(dfphi.s['age']))
                        sigmametallicity_phi_bins.append(np.std(dfphi.s['metals']))

                med_sigmaZ_R = np.median(sigmaZ_phi_bins)
                med_sigmaVR_R = np.median(sigmaVR_phi_bins)
                med_Vphi_R = np.median(df1.s['vphi'])
                med_sigmaVphi_R = np.median(sigmaVphi_phi_bins)
                med_sigmaVZ_R = np.median(sigmaVZ_phi_bins)
                med_N_R = len(df1.s)/(360./5.)  # median of the number of stars in a bin with the same R, we divide by the number of bins
                med_age_R = np.median(df1.s['age'])
                med_metals_R = np.median(df1.s['metals'])
                med_sigmaage_R = np.median(sigmaage_phi_bins)
                med_sigmametals_R = np.median(sigmametallicity_phi_bins)
                
                for j, phi_bin in enumerate(graus):  # !!i: index and phi_bin: value
                    df = df1[(df1['coord_phi'] < (phi_bin + dphi/2.)) & (df1['coord_phi'] > (phi_bin - dphi/2.))]
                
                    # In case there is a bin with 0 stars
                    if len(df.s) > 0:
                        # Compute median for various variables
                        variable_values[0, t, i, j] = len(df.s)/med_N_R - 1. # radially normalised density
                        variable_values[1, t, i, j]  = np.median(df.s['z'])  # Z
                        variable_values[2, t, i, j] = np.median(df.s['vz'])  # VZ
                        variable_values[3, t, i, j] = np.std(df.s['z'])/med_sigmaZ_R -1 # radially normalised sigmaZ
                        variable_values[4, t, i, j] = np.std(df.s['vz'])/med_sigmaVZ_R -1 # radially normalised sigmaVZ
                        variable_values[5, t, i, j] = np.median(df.s['vr'])  # VR
                        variable_values[6, t, i, j] = np.median(df.s['vphi'])/med_Vphi_R -1 # radially normalised Vphi
                        variable_values[7, t, i, j] = np.std(df.s['vr'])/med_sigmaVR_R -1 #  radially normalised sigmaVR
                        variable_values[8, t, i, j] = np.std(df.s['vphi'])/med_sigmaVphi_R -1 # radially normalised sigmaVphi
                        variable_values[9, t, i, j] = np.median(df.s['age'])/med_age_R -1. # radially normalised age
                        variable_values[10, t, i, j] = np.median(df.s['metals'])/med_metals_R -1. # radially normalised metallicity   
                        variable_values[11, t, i, j] = np.std(df.s['age'])/med_sigmaage_R -1. # radially normalised sigmaage
                        variable_values[12, t, i, j] = np.std(df.s['metals'])/med_sigmametals_R -1. # radially normalised sigmametallicity     

                    else:
                        variable_values[:, t, i, j] = 0
                        print(f'The bin with R={r_bin} and phi={phi_bin} has 0 stars in the bin.')
            else:
                continue
            
        #end = time.time()  # end time counter
        #print(f"Running time= {(end-start)/60:.3f} min")
        print("")

    return variable_values

# ——————————Running the function —————————————————————————
values = compute_variables_R_phi_N(snaps, path_sim, path_values, variables, Rmax, Rmin, dr, dphi, graus, radi)
np.save(path_values+'data_variables_R_phi_DV_5_13_N.npy', values)
