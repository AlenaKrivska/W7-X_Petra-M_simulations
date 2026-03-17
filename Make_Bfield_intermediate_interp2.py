# Make_Bfield_intermediate_interp2.py
# Geometry converter + interpolator from VMEC (s,theta,zeta) -> regular (R,Z,phi)
# Inputs: R, Z, zeta, theta, Bx, By, Bz, normalized flux,  on irregular grid 
# Outputs: grid_Rnew, grid_Znew, grid_phinewBxe_interprz_phi_NOnan, 
#          Bye_interprz_phi_NOnan, Bze_interprz_phi_NOnan and
#          fluxn_interprz_phi_NOnan_minusZ on regular grid 

import numpy as np
from scipy.interpolate import griddata
import matplotlib.pyplot as plt
from matplotlib.path import Path

# ============================================================
# Load output from Bfield_reff_nefit_py
# ============================================================

data = np.load("Bfield_reff_output.npz")

R     = data["R"]
Z     = data["Z"]
Bx    = data["Bx"]
By    = data["By"]
Bz    = data["Bz"]
fluxn = data["tfluxn"]
zeta  = data["zeta"]
theta = data["theta"]

ns, ntheta, nzeta = R.shape

# ============================================================
# Convert VMEC toroidal angle zeta -> geometric phi
# ============================================================

phi = -zeta

# ============================================================
# Define NEW regular (R, Z, phi) grid
# ============================================================

grid_Rnew   = np.linspace(4.5, 6.3, 100)
grid_Znew   = np.linspace(-1.1, 1.1, 100)
grid_phinew = np.linspace(0, 2*np.pi, 720)

nR_new   = len(grid_Rnew)
nZ_new   = len(grid_Znew)
nphi_new = len(grid_phinew)

RR_2D, ZZ_2D = np.meshgrid(
    grid_Rnew,
    grid_Znew,
    indexing="ij"
)

# ============================================================
# Allocate output arrays
# ============================================================

Bxe_interprz_phi = np.zeros((nR_new, nZ_new, nphi_new))
Bye_interprz_phi = np.zeros_like(Bxe_interprz_phi)
Bze_interprz_phi = np.zeros_like(Bxe_interprz_phi)
fluxn_interprz_phi = np.zeros_like(Bxe_interprz_phi)

# ============================================================
# 2D interpolation for each phi slice
# ============================================================

print("Starting 2D interpolation over phi slices...")

for k in range(nphi_new):

    print(f"Interpolating slice {k+1}/{nphi_new}")

    kk = k

    R_slice = R[:, :, kk]
    Z_slice = Z[:, :, kk]

    Bx_slice = Bx[:, :, kk]
    By_slice = By[:, :, kk]
    Bz_slice = Bz[:, :, kk]

    # flux surface values
    fluxn_2d = np.zeros((ns, ntheta))
    for i in range(ns):
        fluxn_2d[i, :] = fluxn[i]

    # flatten VMEC grid
    points_2d = np.column_stack((
        R_slice.ravel(),
        Z_slice.ravel()
    ))

    # ========================================================
    # INTERPOLATION
    # ========================================================

    Bx_interp = griddata(
        points_2d,
        Bx_slice.ravel(),
        (RR_2D, ZZ_2D),
        method="linear"
    )

    By_interp = griddata(
        points_2d,
        By_slice.ravel(),
        (RR_2D, ZZ_2D),
        method="linear"
    )

    Bz_interp = griddata(
        points_2d,
        Bz_slice.ravel(),
        (RR_2D, ZZ_2D),
        method="linear"
    )

    flux_interp = griddata(
        points_2d,
        fluxn_2d.ravel(),
        (RR_2D, ZZ_2D),
        method="linear"
    )

    # ========================================================
    # CREATE LCFS MASK
    # ========================================================

    R_lcfs = R[-1, :, kk]
    Z_lcfs = Z[-1, :, kk]

    polygon = np.column_stack((R_lcfs, Z_lcfs))

    path = Path(polygon)

    points_grid = np.column_stack((
        RR_2D.flatten(),
        ZZ_2D.flatten()
    ))

    mask = path.contains_points(points_grid)

    mask = mask.reshape(RR_2D.shape)

    # ========================================================
    # APPLY MASK
    # ========================================================

    Bx_interp[~mask] = 4.0
    By_interp[~mask] = 4.0
    Bz_interp[~mask] = 4.0

    flux_interp[~mask] = 1.7

    # ========================================================
    # SAVE SLICE
    # ========================================================

    Bxe_interprz_phi[:, :, k] = Bx_interp
    Bye_interprz_phi[:, :, k] = By_interp
    Bze_interprz_phi[:, :, k] = Bz_interp
    fluxn_interprz_phi[:, :, k] = flux_interp

print("2D interpolation finished.")

# ============================================================
# Save output for tokamak_plasma_ns.py
# ============================================================

np.save("Bxe_interprz_phi_NOnan.npy", Bxe_interprz_phi)
np.save("Bye_interprz_phi_NOnan.npy", Bye_interprz_phi)
np.save("Bze_interprz_phi_NOnan.npy", Bze_interprz_phi)
np.save("fluxn_interprz_phi_NOnan_minusZ.npy", fluxn_interprz_phi)

np.save("grid_Rnew.npy", grid_Rnew)
np.save("grid_Znew.npy", grid_Znew)
np.save("grid_phinew.npy", grid_phinew)

print("Interpolation finished successfully.")

#Plot"LCFS mask" 
#plt.imshow(mask)
#plt.colorbar()
#plt.title("LCFS mask")
#plt.show()



# Plot Bx field on selected toroidal slice for k from 0 to 719
k = 1   # or other index

plt.figure()
plt.pcolormesh(RR_2D, ZZ_2D, Bxe_interprz_phi[:, :, k], shading="auto")
plt.colorbar()
plt.title(f"Bx on slice k={k}")
plt.show()

# Plot Bx field on selected toroidal slice for k from 0 to 719, 
# if necessary, limit the scale
k = 1   # or other index

plt.figure()
plt.pcolormesh(RR_2D, ZZ_2D, Bxe_interprz_phi[:, :, k], shading="auto",
               vmin=0, vmax=1.3)
plt.colorbar()
plt.title(f"Bx on slice k={k}")
plt.show()


# Plot By field on selected toroidal slice for k from 0 to 719
#k = 1   # or other index
#plt.figure()
#plt.pcolormesh(RR_2D, ZZ_2D, Bye_interprz_phi[:, :, k], shading="auto")
#plt.colorbar()
#plt.title(f"By on slice k={k}")
#plt.show()

# Plot Bz field on selected toroidal slice for k from 0 to 719
#k = 1   # or other index
#plt.figure()
#plt.pcolormesh(RR_2D, ZZ_2D, Bze_interprz_phi[:, :, k], shading="auto")
#plt.colorbar()
#plt.title(f"Bz on slice k={k}")
#plt.show()


# Plot B flux, nomalized to the one on LCFS, on selected toroidal slice 
# for k from 0 to 719
k = 1   # or other index
plt.figure()
plt.pcolormesh(RR_2D, ZZ_2D, fluxn_interprz_phi[:, :, k], shading="auto",
               vmin=0, vmax=1.1)
plt.colorbar()
plt.title(f"B flux on slice k={k}")
plt.show()

# Plot B flux, nomalized to the one on LCFS, on selected toroidal slice 
# Plot several toroidal slices for k from 0 to 719
for k in [0, 180, 360, 540]:
    plt.figure()
    plt.pcolormesh(RR_2D, ZZ_2D, fluxn_interprz_phi[:, :, k], shading="auto",
               vmin=0, vmax=1.1)
    plt.colorbar()
    plt.title(f"B flux on slice k={k}")
    plt.show()


#Plot fluxn on the original VMEC slice with contour function
k = 1
# Create 2D field fluxn on VMEC grid
fluxn_2d = np.zeros((ns, ntheta))

for i in range(ns):
    fluxn_2d[i, :] = fluxn[i]

plt.figure()

plt.tricontourf(
    R[:, :, k].flatten(),
    Z[:, :, k].flatten(),
    fluxn_2d.flatten(),
    levels=20
)

plt.colorbar(label="fluxn")

plt.xlabel("R")
plt.ylabel("Z")
plt.title(f"VMEC flux surfaces k={k}")

plt.gca().set_aspect("equal")

plt.show()



# R–Z slice for selected phi slice
# with contours of magnetic surfaces
k = 1

Bmag = np.sqrt(
    Bxe_interprz_phi[:, :, k]**2 +
    Bye_interprz_phi[:, :, k]**2 +
    Bze_interprz_phi[:, :, k]**2
)

plt.figure(figsize=(6,5))
plt.pcolormesh(RR_2D, ZZ_2D, Bmag, shading="auto",
               vmin=0, vmax=4)
plt.colorbar(label="|B|")
plt.contour(RR_2D, ZZ_2D, fluxn_interprz_phi[:, :, k], levels=15, colors='white', linewidths=0.5)
plt.xlabel("R")
plt.ylabel("Z")
plt.title(f"|B| on slice k={k}")
plt.axis("equal")
plt.show()

# R–Z slice for selected phi slice
# with contours of magnetic surfaces
k = 500

Bmag = np.sqrt(
    Bxe_interprz_phi[:, :, k]**2 +
    Bye_interprz_phi[:, :, k]**2 +
    Bze_interprz_phi[:, :, k]**2
)

plt.figure(figsize=(6,5))
plt.pcolormesh(RR_2D, ZZ_2D, Bmag, shading="auto",
               vmin=0, vmax=4)
plt.colorbar(label="|B|")
plt.contour(RR_2D, ZZ_2D, fluxn_interprz_phi[:, :, k], levels=15, colors='white', linewidths=0.5)
plt.xlabel("R")
plt.ylabel("Z")
plt.title(f"|B| on slice k={k}")
plt.axis("equal")
plt.show()
