# BEM for Nanoparticles

Electromagnetic scattering from nanoparticles of arbitrary shape, computed with a surface integral equation (method of moments / boundary element) solver in Fortran 90. Particle shapes can be generated from Gielis' superformula.

Developed during an internship in computational nanophysics at the University of Technology of Troyes (UTT), France, with Dr. Demetrio Macías.

![Near field of a superformula gold nanostar](images/nanostar_nearfield.png)
*Gold nanostar generated from the superformula (100 nm across, 40 nm thick), illuminated at 700 nm with light polarized along x. The field is concentrated at the arm tips aligned with the polarization, up to about 8 times the incident field.*

## What's in this repository

| File | Contents |
| --- | --- |
| `mom3d-dielectric.f90` | Main solver: meshing, impedance matrix assembly, linear solve, near field |
| `sfm_shape.f90` | Superformula particle geometry and surface mesh |
| `xscatt_mom3d.f90` | Mesh and utility routines included by the solver (sphere and plate grids, triangle neighbours, sorting, table output) |
| `ptcloud.f90` | Curvature-sensitive point cloud with outward normals on a superformula surface |
| `plot_nanostar.py` | Draws the nanostar figure above from the solver output |
| `validate_gold_sphere.py` | Compares the solver with the exact Mie solution for a gold sphere |
| `gielis-superformula-point-cloud.pdf` | Derivation of the surface parametrization, normals and step sizes used in `ptcloud.f90` |
| `scattfield-pic.jpg` | The barycentric approximation formula for the scattered field |
| `CHANGES.md` | Bug fixes and extensions |

## Scattering solver (`mom3d-dielectric.f90`)

The solver follows the surface-current formulation of Rao, Wilton and Glisson (1982), using RWG basis functions on a triangulated surface, with the numerical implementation adapted from Makarov (2002).

- **Materials:** dielectric or metal particles with complex permittivity, using the PMCHWT formulation (electric and magnetic surface currents); perfect conductors are also solved.
- **Geometries** (`type_surf`): superformula particle (`'sfm'`), sphere (`'esf'`) or flat plate (`'gri'`).
- **Barycentric approximation:** each triangle is split into 9 sub-triangles, and the surface integrals are approximated by sums over the sub-triangle centroids:

![Barycentric approximation of the scattered field](scattfield-pic.jpg)

- **Linear solve:** LAPACK `ZGESV`.
- **Output:** the scattered electric field in the z = 0 plane (`nearfield_dec.dat`: x, y, real and imaginary parts of Ex, Ey, Ez) and the surface mesh (`sphere_t3_nodes.txt`, `sphere_t3_elements.txt`).

Settings at the top of the program: `type_surf`, `particle_size` (m), `lambda0` (m), `eps_r` (complex relative permittivity), and mesh resolution `nelemx`, `nelemy`. Superformula parameters are in `sfm_shape.f90`.

### Superformula mesh (`sfm_shape.f90`)

The particle surface is

x = s R1(θ) cos θ R2(φ) cos φ,  y = s R1(θ) sin θ R2(φ) cos φ,  z = s h R2(φ) sin φ,

where R1 and R2 are superformula radii, s is the particle size and h the relative half-thickness. Nodes are placed at equal arc length around the outline and along the thickness, so the mesh stays even along the arms of the star.

### Validation

| Test | Error in \|E\| | Error in complex E | Peak \|E\| solver / exact |
| --- | --- | --- | --- |
| Gold sphere, 50 nm radius, 700 nm (eps = −16.8 + 1.07i) | 0.7% | 3% | 3.70 / 3.67 |
| Dielectric sphere, eps_r = 4, ka = 1.5 | 3% | 8% | |
| Perfectly conducting sphere, ka = 1.5 | 3% | 3% | |

Errors are relative to the exact Mie solution over the near-field grid outside the particle. For the nanostar, refining the mesh from 1,800 to 3,192 triangles changes the field by 2% overall and the tip peak from 7.8 to 8.4.

![Dielectric sphere validation](images/nearfield_dielectric_sphere.png)

## Point-cloud generator (`ptcloud.f90`)

Chooses each step in θ and φ from the local derivative of the superformula radius, so that neighbouring points are roughly a fixed arc length apart, and computes the analytic outward normal at every point. The points and normals were passed to a Poisson surface reconstruction tool to produce triangle meshes. The derivation is in `gielis-superformula-point-cloud.pdf`.

![Point cloud with outward normals](images/superformula_pointcloud.png)

## Building and running

Requires gfortran and LAPACK or OpenBLAS (Ubuntu: `sudo apt install gfortran libopenblas-dev`).

```bash
gfortran -O2 -ffree-line-length-none sfm_shape.f90 mom3d-dielectric.f90 -lopenblas -o mom3d
ulimit -s unlimited          # the solver uses large arrays on the stack
./mom3d                      # nanostar, 3,192 triangles: about 7 minutes, 4 GB of memory

pip install numpy matplotlib
python plot_nanostar.py      # writes nanostar_nearfield.png
```

`xscatt_mom3d.f90` must be in the same folder; it is included at compile time. For a faster run, use `nelemx = 60`, `nelemy = 16` (1,800 triangles, under 2 minutes).

To reproduce the gold-sphere check, set `type_surf='esf'`, `nelemx = 40`, `nelemy = 20`, run the solver, then `pip install scattnlay` and `python validate_gold_sphere.py nearfield_dec.dat`.

## References

- S. M. Rao, D. R. Wilton, A. W. Glisson. Electromagnetic scattering by surfaces of arbitrary shape. *IEEE Transactions on Antennas and Propagation* AP-30(3), 409–418, 1982.
- S. N. Makarov. *Antenna and EM Modeling with MATLAB*. Wiley, 2002.
- J. Gielis. A generic geometric transformation that unifies a wide range of natural and abstract shapes. *American Journal of Botany* 90(3), 333–338, 2003.
- Mesh and utility routines in `xscatt_mom3d.f90` by John Burkardt (GNU LGPL).

## Authors

Main solver: Demetrio Macías and Murphy Conn Griffin. Barycentric approximation, superformula point-cloud generator and write-up: Murphy Conn Griffin (mugriffi@gmail.com). Debugging, validation and nanoparticle extension: 2026.

<!-- Edit this to say exactly which parts of the solver you wrote. -->
