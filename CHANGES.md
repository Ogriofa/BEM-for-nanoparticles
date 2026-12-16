# Changes (December 2026)

Bug fixes found while validating the solver against the exact Mie solution for a sphere.

## `mom3d-dielectric.f90`

| Problem | Effect | Fix |
| --- | --- | --- |
| `Constant4` (interior scalar-potential constant) declared `real`, but its value is purely imaginary | Interior scalar-potential term silently set to zero; dielectric results wrong by ~40% | Declared `complex` |
| Magnetic-current L block used `mu/eps` instead of `eps/mu` (`FactorFi2`, `FactorFi2_2`) | Wrong H-equation block | Corrected factor |
| `Matimp2_2` accumulated from `Matimp_2` | H-equation block overwritten with E-equation values | Accumulate into itself |
| `Matimp_2`, `Matimp2_2`, `DMatsub1` never initialised | Results depended on leftover memory | Set to zero before assembly |
| K (D-matrix) term paired the test edge's sub-point rho's with the source triangle's sub-points | Inaccurate coupling for nearby edges | Test with the centroid rho, integrate the source with its own 9 sub-point rho's (checked against high-order quadrature) |
| Incident direction, polarisation and wave vector (`d`, `Pol`, `kv`) declared `integer` | Wave vector rounded to whole numbers | Declared `real` |
| Incident direction used `cos(phi)` for the z-component | Wrong direction for general angles | `cos(theta)` |
| Incident H field: sign of the y-component of k x E | Wrong H excitation | Corrected cross product |
| Incident H field scaled by `1/(k mu)` | H too large by a factor of c | `1/(omega mu)` |
| Near-field routine: Green's function stored as `real`, only one field component filled, points inside the sphere included, nothing written out | Near field unusable | Rewritten: complex Green's function, all three components, electric and magnetic currents, skips the interior, writes `nearfield_pec.dat` and `nearfield_dec.dat` |
| Stray URL pasted into the far-field routine | Did not compile | Removed |

Default run changed to a unit sphere at ka = 1.5 with relative permittivity 4 on a 24 x 20 sphere grid (912 triangles), so the mesh resolves the wavelength inside the sphere.

## `xscatt_mom3d.f90`

- `quick_sort` sorted an integer array through a `real` interface. Changed to integer.
- `sphere_grid_t3_element` declared its output array with the wrong size.

## `ptcloud.f90`

See the commit message for the point-cloud fixes: superformula radius and derivative formulas, normal vector z-component, phi step size, off-by-one errors, allocation size, singularity check.

## Validation

Scattered near field in the xz-plane (1.06a <= r, |x|, |z| <= 3a) compared with the exact Mie solution (`validate_mie.py`):

| Case | Error in \|E\| | Error in complex E |
| --- | --- | --- |
| Perfectly conducting sphere | 3% | 3% |
| Dielectric sphere, eps_r = 4 | 3% | 8% |

The largest errors are in the points closest to the surface, where the 9-point quadrature is least accurate.

# Nanoparticle extension (December 2026)

- **Complex permittivity** for the particle (`eps_r`), so lossy metals such as gold and silver can be modelled. `epsilon_2`, `c_2` and `k2` are now complex.
- **Superformula particles** (`type_surf='sfm'`): new module `sfm_shape.f90` meshes a 3D superformula surface with the same topology as the sphere grid, placing nodes at equal arc length along the surface (the idea from `ptcloud.f90`).
- **Physical units:** `particle_size` and `lambda0` set the size and wavelength; the frequency is computed from `lambda0`.
- **Near field in the z = 0 plane**, masked by the particle outline, written to `nearfield_dec.dat`.

Validation: 50 nm gold sphere at 700 nm (eps = -16.8 + 1.07i), field in the z = 0 plane compared with Mie theory: 0.7% error in |E|, 3% in complex E; peak enhancement 3.70 vs 3.67 (exact).

Mesh convergence for the nanostar: 1,800 vs 3,192 triangles changes |E| by 2% overall; the peak at the tips changes from 7.8 to 8.4.
