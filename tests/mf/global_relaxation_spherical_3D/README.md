# Global magnetofrictional relaxation in a spherical shell

This example relaxes a static coronal magnetic field between 1 and 2 solar radii. It starts from the AR11158 GONG ADAPT ensemble-mean map of 2011-02-10 02:00 UT, extrapolated as a potential field with a source surface at 2 solar radii. AMRVAC evolves the field under magnetofriction: the velocity follows the local Lorentz force and advects the field. The lower boundary keeps the initial magnetic profile throughout the run. The MF clock measures relaxation time.

## Required external inputs

**This repository does not include `off.bin` or `coords.bin`.** Before running AMRVAC, place the matched AR11158 compact field and coordinate tables in the run directory alongside `amrvac.par`. Compilation can proceed without them. Every MPI rank needs read access to both files at initialization.

The following SHA-256 checksums identify the compact inputs used for the 20-step result below. To recreate the tables from the full AR11158 common-potential export, use the sampling indices in “Relation to the production case” and the binary layout under “Files”.

| Input | SHA-256 |
|---|---|
| `off.bin` | `587afd0755a79495b200232ed38071cfb1aa9002ff51b584576c87a82d316c09` |
| `coords.bin` | `c24da1a3f7356bc5bbb76ff377212ffa1e5f1cb181dcbd864d14987ac37a9583` |

## Files

- `mod_usr.t` reads the spherical field table, sets CGS units, and registers four callbacks. `initglobal` normalizes the field. `initgrid` interpolates its three components and sets the initial velocity to zero. `specialbound` supplies the two radial boundaries. `mf_diffusion_dt` applies the metric-dependent MF timestep bound used in the zero-resistivity relaxation.
- `amrvac.par` selects the mesh, boundaries, MF coefficients, numerical scheme, and output schedule.
- `off.bin` and `coords.bin` supply the initial field. Each MPI rank reads both files. The field file starts with four little-endian 32-bit integers (3, 23, 24, 48), followed by 64-bit floats in Fortran order: component, radius, colatitude, longitude. Components are Br, Btheta, Bphi in gauss. The coordinate file contains the three increasing axes in that order, in solar radii and radians.

## Mesh and boundaries

The mesh has 16 × 24 × 48 uniform cells in radius, colatitude, and longitude, on one level with 8³ cells per block. In the parameter file angles are fractions of a full turn. Colatitude spans 0 to 0.5 and longitude spans 0 to 1.

| Boundary | Prescription |
|---|---|
| Inner radius | Sample the time-independent initial field at the ghost-cell coordinates, extrapolating radially from the innermost table interval. Set ghost velocities to zero. The first ghost layer is protected from the solver's radial divergence repair. |
| Outer radius | Continue the last physical cell's radial flux with constant r²Br. Set tangential magnetic field and velocity to zero in the ghosts. Outer divergence repair is disabled. |
| North and south poles | Use AMRVAC's spherical pole exchange. |
| Longitude | Periodic over the full circle. |

The six cell-centered variables use Linde divergence control with `divbdiff=0.8`, HLL fluxes, the van Leer limiter, and three-stage time stepping. The input friction coefficient is 5 × 10⁻¹⁶ s cm⁻², the velocity cap is 60 km/s, and the inner and outer radial damping lengths are 0.0005 and 0.05 solar radii. Explicit and hyper-resistivity are zero.

## Build and run

From the AMRVAC repository root, with GNU Fortran and MPI available:

```sh
export AMRVAC_DIR="$PWD"
cd tests/mf/global_relaxation_spherical_3D
"$AMRVAC_DIR/setup.pl" -d=3 -arch=default
make
mpirun -np 2 ./amrvac -i amrvac.par
```

The default run writes `global_mf0000.dat` at initialization, `global_mf0001.dat` at step 20, and `global_mf.log` every five steps. On solver commit `fb8dceca`, a two-rank run reached code time 0.04322926838. All six fields were finite in all 18,432 cells at both outputs. The initial velocity was zero, and the magnetic field evolved. These checks establish initialization, boundary handling during evolution, and output on the small mesh. Assessing force-free equilibrium requires a longer run and force and divergence diagnostics.

## Relation to the production case

The original AR11158 relaxation used a 200 × 240 × 480 base mesh, stretched colatitude, current-based refinement, and 200,000 iterations. This test uses a coarse uniform mesh and a point-sampled input table for a short local run. It retains the radial prescriptions, physical coefficients, and timestep bound. It requires no SHARP frames, observation clock, or restart.

The full common-potential export has shape (3, 202, 240, 480) and SHA-256 `88d37f2072ad17a4680273dbc3baea7b39d8daf3bd680c38e5579288f99e7c2f`. The compact table takes zero-based radial indices 0, 1, 11, …, 191, 200, 201; colatitude indices 4, 14, …, 234; and longitude indices 4, 14, …, 474. This sampling preserves the selected field values and radial endpoints. It does not perform flux-conservative rebinning.
