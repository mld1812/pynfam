pnFAM performance changes (December 2026)
=========================================

These changes make pnFAM faster and reduce its memory use. They are not meant to
change any physics: results should agree with the previous code to roundoff.

The comparisons below are with commit `9f6a586` (branch `llnl`) unless noted. The
experimental KPM solver is separate work and is not described here.

Summary
-------

| # | Change | Main files | Main effect |
|---|--------|------------|-------------|
| 1 | Faster Broyden mixing | `pnfam_broyden.f90`, `pnfam_solver.f90` | Less work and memory in the mixing |
| 2 | Block-by-block densities and mean fields | `pnfam_hamiltonian_blas.f90`, `hfbtho_solution.f90` | About 30% less time per iteration, much less memory |
| 3 | Broyden vectors without zero amplitudes | `pnfam_broyden.f90`, `pnfam_storage.f90` | Less memory |
| 4 | Table of radial matrix elements for the two-body current | `pnfam_spatial_mtxels.f90`, `pnfam_extfield_2bc.f90` | 234 min -> 0.93 min (16 shells, 20 threads) |
| 5 | Coulomb table as a matrix product | `hfbtho_solver.f90` (HFBTHO) | Several seconds less startup per energy point |
| 6 | Basis transformations skip zero columns | `pnfam_type_blockmatrix.f90`, `pnfam_type_bbm.f90` | About 9% less time per iteration at 28 x 4 |
| 7 | Smaller GMRES basis | `pnfam_solver.f90`, `pnfam_broyden.f90` | 1295 -> 344 MB (28S) |

| 8 | Two-body current in momentum space (replaces the method of change 4) | `pnfam_extfield_2bc_fast.f90` | 0.93 min with 20 threads -> 2.6 s with 1 thread (16 shells) |

Changes 1 and 2 are based on the `fitting` branch of the pnFAM version from Evan Ney
and Tong Li, with some fixes. The others are new.

Building
--------

pnFAM links to the HFBTHO library, so for change 5 the library must be rebuilt first:

    cd exes/hfbtho_blocking_ba9f1a8/src
    make hfbtho_main                          # also builds libhfbtho.a
    cd ../../pnfam
    make pnfam_main.x
    cp pnfam_main.x ..

(Starting from the top `pynfam` directory.) Copying `src/hfbtho/hfbtho_main` to
`exes/` is optional. It only affects the HFB calculations, not pnFAM.

With more than one thread, set `OMP_STACKSIZE=256m`. Without it pnFAM can crash with
a segmentation fault. This was already the case before these changes.


Details
=======

1. Broyden mixing
-----------------

`qrpa_broyden` in `pnfam_broyden.f90`.

- The matrix of overlaps between stored iterations is kept (`beta_store`). Each
  iteration adds one row and column instead of recomputing the whole matrix.
- The linear system is solved directly (`DSYSV`), and the update of the solution
  is a single matrix-vector product.
- In `ifam`, the first iteration skips the residual interaction when it starts
  from zero amplitudes, where it is zero anyway (argument `from_zero`). It is still
  computed when starting from stored amplitudes.

2. Densities and mean fields
----------------------------

`density`, `meanfield` and `pairingfield` in `pnfam_hamiltonian_blas.f90`.

- Intermediate arrays are sized for one block of the block matrix at a time instead
  of the whole basis. This is where most of the memory reduction comes from.
- The formulas for the mean fields are the same as before.
- `hfbtho_solution.f90` has a new array `num_spin_dw`, the number of spin-down
  states in each block.

Two fixes relative to the `fitting` branch: `add_mul_1d` no longer reads an array
that may be uninitialized, which could give NaN, and variables missing from the
OpenMP `SHARED` lists were added.

3. Broyden vectors without zero amplitudes
------------------------------------------

HFBTHO's pairing cutoff sets U and V to zero for quasiparticles above the cutoff,
so all amplitudes involving them are exactly zero. The Broyden vectors now leave
them out. `init_broyden` sets up the list of stored amplitudes (`bro_map`).

The output has a new line showing how many are kept:

    Broyden vector size: 40432 of 400972

The file format for stored amplitudes (`use_fam_storage`) is unchanged.

4. Two-body current
-------------------

(Since December 29, 2026, pnFAM uses the faster method of change 8, which is described in README_2bc.md under
"Momentum space method". It does not need this table. The method below is still available with `debug` = 1
in `pnfam_extfield_2bc.f90`.)

Almost all the time was spent in `MatrixElement_radx`, which computes the radial
matrix elements of the Gaussians. These depend only on the radial quantum numbers,
but were recomputed for every pair of z quantum numbers and every spin combination.

- `build_radial_table` computes them once, before the contraction, and
  `MatrixElement_radx` looks them up. The table is shared by all threads and is
  freed after the contraction.
- If the table would be larger than 16 GB (`radtab_max_gb`), it is not built and the
  sums are done directly as before. That direct sum is also about twice as fast now,
  because it no longer evaluates `(-1)**n` as a power.
- The work arrays of each thread are about 70% smaller. They had space for
  Gaussians and pairing fields that are not used.

The output shows the size of the table:

    * Tabulating radial matrix elements (    4.50 GB)...

At 16 shells each pnFAM process used about 5 GB while computing a .tbc file, so
check the memory of the node before running many of them at once.

Not changed:

- The pairing (Delta) part, which was unfinished and disabled at that time. It was added later
  (see `README_2bc.md`), uses the same table, and makes the contraction about 1.4 times as long (150Sn, 10 shells).

P terms (`two_body_current_usep = .true.`): these were added to the table later (December 2026).
For K = +1 and -1 they were in a slow routine (`MatrixElement_rad_cmplx`) before.

| K = 1, 1 thread | Before | With the table |
|---|---|---|
| 48Ca, 5 shells | 51 s | 0.25 s |
| 48Ca, 6 shells | 287 s | 0.8 s |
| 150Sn, 10 shells, with Delta | (about 10 hours, estimated) | 69 s (34 s without P terms) |

- Only the matrix elements with the momentum of particle 1 are stored. Those of particle 2
  follow from exchanging the particles (`MatrixElement_pdGr`).
- The table is about 1.75 times as large for K = +1 and -1 (7.8 instead of 4.5 GB at 16 shells).
  If it is larger than the limit of 16 GB, a table without the P terms is used if that fits.
- Without the table, the P terms are calculated with real numbers instead of quadruple precision
  complex numbers (`MatrixElement_dxpy`), which is also faster than before.

The .tbc format was not changed by this, and .tbc files from before are still valid (except for the
P terms, see `README_2bc.md`).

5. Coulomb table
----------------

`coulom` in `exes/hfbtho_blocking_ba9f1a8/src/hfbtho/hfbtho_solver.f90`.

pnFAM calls HFBTHO with zero iterations at startup to reconstruct the HFB solution.
This computes the Coulomb table each time, so it matters for every energy point and
not only for the HFB calculation.

- For the HO basis, the mesh is a product of a mesh in r and a mesh in z. The
  integrand is then a function of (r,r') times a function of (z,z'), and the
  integral over u becomes one matrix product.
- For the THO basis the mesh is not a product. The original loop is used, but
  quantities that depend only on the integration point are computed once. The code
  checks the mesh to decide which version to use.

6. Basis transformations
------------------------

`triprod` in `pnfam_type_blockmatrix.f90` and `triprod_bbm_quad` in
`pnfam_type_bbm.f90`.

- `pack_columns` stores a copy of U and V without the columns that are zero due to
  the pairing cutoff, and `triprod` multiplies only those. It must be called again
  if the matrix changes. This is done once for `Wn` and `Wp` in
  `init_pnfam_solver`.
- The loop over blocks is parallelized with OpenMP.
- `triprod_bbm_quad` uses pointers instead of copying all three input matrices for
  each quadrant of the result.

7. GMRES basis
--------------

`gmres` in `pnfam_solver.f90`.

- The basis vectors leave out the zero amplitudes, as in change 3.
- The basis is no longer set to zero at the start, so memory is only used for the
  iterations actually done rather than for `max_iter`.


Measured effect
===============

Changes 1-3, one thread, peak memory of pnFAM:

| Nucleus | Before | After | Broyden vector kept |
|---------|--------|-------|---------------------|
| 28S     | 1517 MB | 359 MB | 10% |
| 163Gd   | 1570 MB | 484 MB | 44% |
| 290Fm   | 1443 MB | 461 MB | 72% |

For 290Fm the time per iteration went from 0.93 s to 0.65 s.

Change 4, 150Sn with 16 shells, 20 threads:

| K | Before | After |
|---|--------|-------|
| 0 | 234 min | 0.93 min |
| 1 | 230 min | 0.94 min |

Changes 5 and 6, time for one energy point on a dane node, compared to the code with
changes 1-4:

| Ranks x threads | 150Sn, 16 shells | 290Fm |
|-----------------|------------------|-------|
| 1 x 1           | 16.8 -> 9.3 s    | 25.3 -> 17.7 s |
| 1 x 4           | 6.0 -> 4.0 s     | 9.9 -> 7.5 s |
| 28 x 4 (full node) | 10.1 -> 7.3 s | 17.6 -> 14.1 s |

Most of this is change 5. Each layout was only run once or twice, so differences of
a few percent are not significant.


Tests done
==========

Each case compares the new code with the code before the change.

| Test | Result |
|------|--------|
| 28S, 163Gd (odd), 290Fm, beta-plus, short Broyden history, no residual interaction | Same number of iterations; printed strengths of each iteration agree to 4e-10 or better |
| 150Sn, 16 shells, with .tbc file | Final strengths agree to about 14 digits (changes 5-6) |
| Finite temperature (T = 1 MeV, 6 shells) | Final strengths agree to about 14 digits (changes 5-6) |
| GMRES to convergence (28S), and with restarts | Agree to about 11 digits or better |
| KPM, 8 iterations | Agrees to 4e-13 |
| Restart from stored amplitudes (changes 1 and 3) | Old files work with the new code and the reverse |
| .tbc files, 150Sn, 10 and 16 shells, K = 0 and 1 | Agree with the files computed earlier to 2e-16 and 2e-14 (largest values about 0.1) |
| .tbc files, small cases: K = 0, 1, -1, with and without P terms, 1 and 4 threads, with and without the table | Agree to about 1e-16 |
| Change 8: .tbc files, 150Sn (K = 0, 1) and 268Cf (with pairing and P terms), 16 shells | Agree with the files from the older method to 2e-15 (largest values about 0.1) |
| Change 8: 21 small cases, bounds checks, 1 and 4 threads, GMRES | Fields agree to 2e-15, no errors, identical files, strengths agree to 1e-7 (convergence limit) |
| Coulomb table, all four combinations of mesh and parity | Agrees to 3e-15 (relative) |
| HFB energies, HO and THO basis | Agree to all printed digits |
| HFB energy without reflection symmetry | Differs by 1e-6 MeV, converged in 63 instead of 64 iterations |
| Array bounds checks, small cases | No errors in the code (see below) |

Not tested: the contour executable (`README_ctr.md`), finite temperature with
changes 1-4 against the original code, and runs through the pynfam Python workflow.


Things to know when comparing results
=====================================

- **Signs of amplitudes.** The overall sign of each quasiparticle state is arbitrary.
  Rebuilding HFBTHO changed some of these signs, also with the old source code.
  Strengths and the absolute values of amplitudes are not affected, but the signs of
  Re and Im in the amplitude tables can be. To compare them, build the old and new
  code with the same HFBTHO library, or compare the |amp| column.
- **Stored amplitudes.** For the same reason, do not restart from amplitudes stored
  before HFBTHO was rebuilt.
- **LANCZOS.** For 28S this solver gives NaN after a few iterations, both with the
  original code and with these changes. This has not been investigated.
- **Bounds checking.** With `-check bounds`, ifx 2023.2.1 stops in `meanfield` with
  "Subscript #3 of the array MF has value 3". This is a false alarm: the check uses
  the value a loop variable had before the parallel region. With the OpenMP
  directive of that loop removed, the same code runs without errors.


Suggested checks
================

1. Compute a .tbc file for a nucleus that already has one, in a new directory, and
   compare the strengths obtained with each. pnFAM reads an existing .tbc file
   instead of computing it, so the old file must not be in the directory.
2. Run a few energy points with the old and new executables and compare `Strength`
   in the .dat files and the number of iterations.
3. Run a complete calculation through pynfam and compare the rates.
4. Run the cases listed above as not tested, if they are needed.


Number of threads on dane
=========================

A dane node has 112 cores. The best layouts measured were:

| Calculation | Ranks per node | Threads |
|-------------|----------------|---------|
| .tbc files only (`rerun_mode` 2), older method | 4 | 28 |
| FAM energy points | 28 | 4 |

pynfam uses two of the ranks for coordination when running one nucleus, so 4 ranks
are needed to compute K = 0 and K = 1 at the same time.

Start with `srun --mpibind=off --cpu-bind=cores`. By default, mpibind can give ranks
fewer cores than requested, which made some runs about three times slower.
