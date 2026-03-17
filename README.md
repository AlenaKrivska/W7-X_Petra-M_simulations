# W7-X_Petra-M_simulations
Files useful for the Petra-M simulations of W7-X ICRH antenna

# Make_Bfield_intermediate_interp2.py
# Geometry converter + interpolator from VMEC (s,theta,zeta) -> regular (R,Z,phi)
# Inputs: R, Z, zeta, theta, Bx, By, Bz, normalized flux,  on irregular grid 
# Outputs: grid_Rnew, grid_Znew, grid_phinewBxe_interprz_phi_NOnan, 
#          Bye_interprz_phi_NOnan, Bze_interprz_phi_NOnan and
#          fluxn_interprz_phi_NOnan_minusZ on regular grid
