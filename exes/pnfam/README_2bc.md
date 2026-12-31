The pnFAM Quick Reference - Contour Executable
=========================

pnFAM now has the ability to include two-body beta-decay operators 
coming from the two-body nuclear current. These are treated in mean-field
theory and act as corrections to the typical one-body operators coming
from the one-body current. As such, there are no "new" operators for
the two-body current. Instead, there is a two-body current mode, which
specifies whether to compute to one-body, two-body, or one-plus-two-body
contribution for the standard one-body operators described in the main
pnfam documentation.

Status of Implementation
------------------------

Both the mean field (Gamma, 2021) and the pairing field (Delta, December 2026) of the
two-body Gamow-Teller operator are implemented for the full pnFAM calculation. The 3rd digit
of `two_body_current_mode` selects them: 1 = Gamma, 2 = Delta only, 3 = Gamma and Delta
(for example 113000 instead of 111000). The approximations (nuclear matter, DME) only have Gamma.

The operators P (vector current, 4th digit) and PS0 (axial charge, 5th digit) also have the full
Gamma and Delta (digit = 3, December 2026), see "Vector current and axial charge" below. So do the
spin-dipole operators (6th digit = 4 or 5, December 2026), see "Spin-dipole operators".

Pairing field
-------------

For beta-minus, the two-body external field is (exchange p and n for beta-plus)

    F_pn = ( Gamma_pn , Delta(+)_pn ; -Delta(-)_pn , 0 )

    Delta(+)_ac = sum_bd J_{ac,bd} kappa_bd    b,d = neutrons    Omega_a + Omega_c = +K
    Delta(-)_ac = sum_bd J_{bd,ac} kappa_bd    b,d = protons     Omega_a + Omega_c = -K

with J the matrix elements of the current that is not antisymmetrized. Some things to note:

- The current changes the charge in one direction, so it is not hermitian. Delta(+) and
  Delta(-) are different matrices (`mat12` and `mat21`), and each depends on the pairing tensor
  of one species only. Delta(+) is zero if the neutrons are not paired, Delta(-) if the protons
  are not.
- The lower right corner is -(Gamma_np)^T = 0. With this, every quadrant in the QP basis has
  only one block per row and column, and the block matrix type does not need to be extended.
- The blocks of Delta connect different states than the blocks of Gamma. They are set up in
  `init_pairing_mapping`.
- The contact current also has a pairing field (`contact_2bc_pairing`). A pair of like nucleons
  at the same point is a spin singlet, so it depends only on cD = d1 + 2*d2, like the mean field.
- With `debug` = 1, 2 or 3 in pnfam_extfield_2bc.f90, Gamma and Delta are calculated with the older
  algorithms, for comparisons: 1 = separable with a table of radial matrix elements (the default until
  December 2026), 2 = separable, 3 = non-separable. 2 and 3 are slow, and include the contact term. They neither
  read nor write .tbc files, and can't be used with 2nd digit = 5 (they don't split up direct and exchange parts).

Gamma, Delta and the resulting F20 and F02 were compared with an independent brute-force
calculation in small bases (3 and 4 shells) and agree to about 1e-13.

Regulator
---------

The two-body currents have terms with zero range (the contact term, and a part of the pion exchange). In the pairing
field they are singular: without a regulator the result depends on the pairing window and on the size of the basis. By default
there is none. The options (since December 31, 2026) are

    two_body_current_regulator  = 0: none (default)
                                  1: exp(-q^2/cutoff^2), with the momentum transfer q between the two nucleons
                                     (S^2 of Park et al., PRC 67, 055206 (2003), Eq. 22; they use 500 to 800 MeV)
    two_body_current_reg_fields = 1: only Gamma, 2: only Delta, 3: both (default)
    two_body_current_cutoff     = cutoff in MeV (default 500)

- It is used for all pion-exchange terms and the contact term, of all operators with the full current (GT, P, PS0, RS0, RS1, RS2).
  The approximations (nuclear matter, DME) have no regulator: the program stops if one is requested for their Gamma. With
  reg_fields = 2 they can be used, and nothing changes for them.
- In Park et al., the regulator belongs to the operator, so it acts on Gamma and Delta (3). With 1 or 2, the two fields come
  from different operators. This is meant for tests.
- The low-energy constant cd depends on the regulator and on the cutoff. The constants fitted by Park et al. are for wave functions with a
  strong short-range repulsion, and should not be used with HFB densities.
- The contact term is cd*i*(sigma1 x sigma2)*(tau1 x tau2)_-/i times a gaussian. For the spin-dipole operators, both nucleons couple to
  the leptons with the weight 1/2 in this term.
- Other regulators can be added in `setup_gaussians` (pnfam_extfield_2bc_fast.f90), as long as they depend only on the momentum
  transfer: the regulated Y0 must be a sum of gaussians. A regulator that depends on the relative momentum of
  the nucleons (non-local) needs a different method and is not available.
- .tbc files contain the regulator. A file with a different regulator is not used, and every pnFAM run would then calculate the two-body
  current again. Delete the .tbc files if you change the regulator for an existing HFB solution. New values of c3, c4 and cd do not need a new file.
- Programs from before this change ignore these parameters without a message. The header of the output shows the regulator.
- With `debug` = 1, 2 or 3 (older algorithms) there is no regulator.

Gamma and Delta with the regulator were compared with an independent reconstruction in small bases (39 cases: all operators and K, beta-
and beta+, odd N, odd Z, odd-odd, T > 0) and agree to about 1e-14. For a large cutoff the results without a regulator are recovered.

Vector current and axial charge
-------------------------------

The full two-body currents for P and PS0 are in pnfam_extfield_2bc_fast.f90. The operators are the
pion-exchange terms of Park et al., PRC 67, 055206 (2003), Eq. 23, at q=0, with r = r1-r2:

    V  = -gA^2/(4 Fpi^2) (tau1 x tau2)_- r (sigma1.grad)(sigma2.grad) Y0
    A0 = -gA  /(4 Fpi^2) (tau1 x tau2)_- (sigma1+sigma2).grad Y0

- V is the published expression, only written differently. It is equal to i[V_pi, sum_i tau_-(i) r_i],
  as required by current conservation.
- A0 has the opposite sign of the published Eq. 23. This sign follows from the momentum space
  expressions in the same paper (Eqs. B2 to B5), and it enhances the one-body axial charge.
- They contain no low-energy constants, only gA, Fpi and the pion mass. The terms proportional to
  the momentum transfer q are neglected, as for GT.
- Y0 is the same sum of gaussians as for GT. In symmetric nuclear matter this changes the result by
  about 1 % (axial charge) and 5 % (vector) compared to the exact Yukawa function.

The isospin operator tau1 x tau2 needs one spectator, so there is a direct term proportional to the
difference of the neutron and proton densities (for PS0; it is zero for P because of time-reversal
symmetry), an exchange term with the sum of the densities, and the pairing fields.

The method is the same as for GT, see "Momentum space method" below. It takes seconds, so the fields
are calculated in every run, also for the cross terms, and there are no .tbc files.

Gamma, Delta, F20 and F02 were compared with an independent brute-force calculation in small bases
(beta-/beta+, K = 0,+-1, odd N, T > 0): they agree to about 1e-13. The cross terms PS0xRS0 and RS0xPS0
(PxR and RxP, ...) of different runs agree, and in spherical nuclei K = 0 and K = 1 are equal.

Comparison with the approximations: two-body part of the 2-quasiparticle amplitudes below 12 MeV
relative to the one-body part (K = 0), before the residual interaction:

    nucleus, shells   operator   Fermi gas (1)   DME (2)   Full, Gamma   Full, Gamma+Delta
    150Sn, 10         P            +0.246        +0.097      +0.169          +0.186
    150Sn, 16         P            +0.246        +0.096      +0.168          +0.188
    268Cf, 16         P            +0.248        +0.097      +0.178          +0.182
    150Sn, 10         PS0          +0.685        +0.393      +0.566          +0.565
    150Sn, 16         PS0          +0.681        +0.390      +0.559          +0.557
    268Cf, 16         PS0          +0.687        +0.394      +0.564          +0.557

- The Fermi gas version of P had the wrong sign until December 29, 2026, so older results with 4th
  digit = 1 have a reduction of P instead of an enhancement. In symmetric nuclear matter both Fermi gas
  versions are equal to the full current, for a nucleon with the momentum P set in the code.
- The DME is smaller because it uses j0(kF r) for the transition density. For operators that are
  linear in the momentum, the full current gives 3 j1(kF r)/(kF r) for a nucleon at the Fermi surface.

The full axial charge is not a local operator, so the PS0 transition density (transition_density_0m)
contains only the one-body part (there is a warning in the output).

Spin-dipole operators
---------------------

RS0, RS1 and RS2 (and RS0I, RS1I) are the first-order terms of exp(-iq.r) times the Gamow-Teller
operator, so they get a two-body part from the same axial current. At finite q, each term of the two-body
current has the factor exp(-iq.r_i), where i is the nucleon that couples to the leptons (Park et al., Eq. A5;
the other nucleon only absorbs the pion). With GT = GT(1) + GT(2) split up in this way,

    [r sigma]_JK  ->  [r sigma]_JK - [r1 GT(1)]_JK - [r2 GT(2)]_JK

- GT(1) has the terms with tau2 (sigma2.grad), (sigma1 x grad)(sigma2.grad) and k1 (sigma2.grad). In the c3 term, the
  nucleon that couples to the leptons is not the one that changes its charge.
- It is not enough to multiply the Gamow-Teller field by r: the nucleon i can be the one that is
  contracted with the density. (In the exchange term, r_i differs from the center of the pair by half the
  distance.)
- The minus sign is the relative sign of the one-body operator -sigma*tau and the two-body part of GT.
- The contact term is a factor of the one-body operator, like for GT, and has a pairing field.
- RS0I and RS1I have the factor I(r_i) at the same nucleon. It is applied as a matrix in the oscillator basis.
  For 150Sn with 10 shells, this has an error of about 1e-4 in the low-energy amplitudes.

The current also has a term that is proportional to q itself, with the constant c6 (= 5.83, the same value as in
the spin-current option of GT):

    RS1  ->  RS1 - sqrt(6) (1+c6)/4 * 1/(2 M Fpi^2) * (tau1 x tau2)_-/i * [sigma1_K (sigma2.grad) + sigma2_K (sigma1.grad)] Y0

It has the same order in q as the others, but it is not part of the Gamow-Teller current at q = 0. It only contributes
to J = 1. 6th digit = 5 includes it, 4 does not. For RS1I, the derivative of I(r) is neglected in this term. The pion-pole terms
are left out, like in the one-body operators.

The effect relative to the one-body operators, for 2-quasiparticle amplitudes below 12 MeV (150Sn, 10 shells,
c3 = -3.1962, c4 = 3.1962, cD = 0, before the residual interaction):

    operator   SNM (1)   DME (3)   Full: exchange   direct    Gamma    Gamma+Delta
    GT                   -0.234        -0.238       +0.049    -0.189     -0.193
    RS0        -0.074    -0.104        -0.091       +0.056    -0.035     -0.044
    RS1, K=0   -0.115    -0.153        -0.152        0.000    -0.152     -0.162
    RS2, K=0   -0.152    -0.197        -0.194       +0.072    -0.123     -0.128

The DME agrees with the exchange part of the full current to about 0.01. It has no direct term, which is the
reason for the differences in RS0 and RS2.

All fields were compared with an independent brute-force calculation in small bases (26 cases: beta-/beta+, all K, contact
and P terms, c6, odd N, T > 0): they agree to about 1e-13. Cross terms from different runs agree, and in spherical
48Ca the strengths for K = 0, 1, 2 are equal.

RS0 (RS1) and RS0I (RS1I) are calculated together, and only once per run. With 16 shells (150Sn) and 1 thread, this
takes 17 s for J = 0, 13 s for J = 1 and 12 s for J = 2.

Before December 29, 2026, the contact term was wrong if the 6th digit was 3 (DME) and cD was not zero, because the
density was not set. Results with cD = 0 were not affected.

Implementation Overview
-----------------------

A two-body external field appears in linear response theory in the exact same
way as the two-body hamiltonian. Therefore including it requires computing
two-body matrix elements of the external field and then contracting those
matrix elements with the one-body density matrices to obtain a one-body operator.

### The Problem:
The spatial pieces of the two-body matrix elements of the current are tricky because
they contain Yukawas and derivatives of Yukawas. Yukawas are problematic because
for two-body matrix elements in:

1. coordinate space, the finite range requires a very large integration mesh
2. configuration space, they are not separable in coordinates and therefore require
   and unreasonable amount of nested loops.

### Using Gaussians
To combat this, we approximate the Yukawas as a sum of gaussians. Yukawas are singular at r=0
and gaussians are not, their matrix elements contain an extra factor of r^2, and so the matrix
element *integrand* of Gaussians and Yukawas can agree quite well. CPC 180 (2009) 1013-1040
desribes how two-body matrix elements of Gaussians can be computed in the axial HO basis using
analytic functions of the HO quantum numbers. Derivatives of Yukawas are treated by integrating
by parts to act the derivatives on the HO wavefunctions. These in turn can be expressed as sums
of other HO wavefunctions, allowing the use of the analytic matrix element expressions everywhere.

### Momentum space method (default since December 29, 2026)
This is implemented in pnfam_extfield_2bc_fast.f90 for GT (with the momentum terms), P, PS0 and the spin-dipole operators.
A gaussian of r1-r2 is separable in momentum space: exp(iq(r1-r2)) is one factor for each nucleon.

    <ij|G|kl> = sum_q w_q F_ik(q) F_jl(-q)       F_ik(q) = <i|exp(iqr)|k>

- F is known analytically for oscillator functions (Laguerre polynomials). Because the integrand is
  a polynomial times a gaussian, the integral is exact with about one point per oscillator shell, separately
  for z and for the perpendicular direction.
- Derivatives of the gaussian are powers of q. Positions and momenta of a nucleon change F_ik into a few F with i+-1 or k+-1.
- For given spins of all four states, only a few terms contribute. They are listed in `spin_terms`, which is
  all that has to be added for a new operator of this type.
- The densities are contracted with the z part first and then with the radial part. Both steps are
  matrix products (dgemm), and nothing is calculated again for each pair of z quantum numbers.

| 1 K component | Before | Now, 1 thread |
|---|---|---|
| 150Sn, 10 shells, Gamma+Delta | 39 s, 1 thread | 1.4 s or less |
| 150Sn, 16 shells, Gamma | 0.93 min, 20 threads | 2.6 s |
| 268Cf, 16 shells, Gamma+Delta, with P terms | 1.2 to 1.4 min, 16 threads | 7 s |

The whole pnFAM process used 0.5 GB for the last case (4 threads). The table of the older method alone has 4.5 to
8 GB. The .tbc files of the last two cases agree with the ones from the older method to 2e-15 (largest values
about 0.1), and so do Gamma, Delta, F20 and F02 in 21 small cases (beta-/beta+, K = 0,+-1, with and without P
terms, odd N, T > 0). The result does not depend on the number of threads.

The next two sections and the summary describe the older method (`debug` = 1).

### Cartesian Expansion
The z-component of Gaussian matrix elements is simplest, because it involves 1D cartesian HO
wavefunctions. The (radial,angular)-component is more complicated because the two coordinates are
coupled. As described in the CPC paper, one can expand the (radial,angular) part of the HO wavefunctions
in 1D cartesian HO wavefucntions. A Gaussian is also trivially separable in all 3 cartesian coordinates.
Using this, we can break the matrix element V(r,phi,z) into V(r,phi) = C(x,y)*V(x)*V(y) and V(z).
This allows us to only need 1D cartesian matrix elements of a Gaussian and derivatives of 1D cartesian
HO wavefunctions.

### Computational Scaling
The best method for computing the two body contributions is to work in configuration space and take
advantage of separability in the interaction. The following discuss this scalability of this approach
in terms of the number of oscillator shells N.

Yukawas are not separable, so to contract their matrix elements with the 1-body densities we need
6 loops over the 3 quantum numbers to populate the 2 indices of the mean field, and 6 loops to contract
the remaining 2 indices of the two-body matrix elements with the density, which is O(N^12).

Gaussians and axial HO wavefunctions can both separate into f(r,phi)*g(z). The contraction can then
separate into 2 sets of nested loops, one treating just the (r,phi) quantum numbers and the other
treating just the (z) quantum numbers. We still need 6 loops over all three quantum numbers to populate
the 2 indices of the mean field, but the contraction ove the remaining 2 indices is split into a
contraction over just (r,phi) quantum numbers, which is then O(N^10), followed by a contraction over
just (z) quantum numbers, which is O(N^8).

For comparison, computing matrix elements for the 1-body external field contains 2 loops over the whole
basis. The basis size is N*(N+1)(N+2)/6 ~ N^3, so the 1-body extfield is O(N^6).

### Solution summary:

1. We express the current in spherical components so it aligns with the existing
   implementation. For example, GT operator is split into K=+1,0,-1, each of these components
   will have a 2BC correction.
2. We fit a small set of gaussians to the Yukawa and use integration by parts for derivatives
   to express the current matrix elements entirely in terms of matrix elements of gaussians.
   We then borrow existing gaussian matrix element routines from HFBTHO.
3. We contract the two-body matrix elements with the one-body density matrices to construct the
   two-body external field, using separability of the interaction to make the computation feasible.

Code structure
-----------------------
Several modules were added to explicitly handle the two-body current:

- pnfam_spatial_mtxels.f90
- pnfam_type_extfield_2bc.f90
- pnfam_extfield_2bc.f90
- pnfam_extfield_2bc_fast.f90

pnfam_extfield_2bc_fast.f90 calculates the finite-range fields of all operators with the momentum space
method. The others contain the older method for GT, and the contact term of the pairing field:
pnfam_spatial_mtxels.f90 contains the methods for computing two body matrix elements
of gaussians and derivatives of gaussians. pnfam_type_extfield_2bc.f90 contains methods
to compute and store two-body matrix elements of the current operator. pnfam_extfield_2bc.f90
computes the contraction of the current with the one body density matrices.

The external field setup is moved from pnfam_setup.f90 to pnfam_solver.f90, where the two-body
current can be added to the usual one-body current external field, or computed by itself, depending
on the mode. pnFAM is then run as usual using the resulting external field matrix.

Storage
------------------------
The contracted two-body external field of GT is stored in a file with extension .tbc. Future
calculations for the same nucleus can skip the computation by reading from this file. This was necessary
when the calculation took hours. Now it only saves some seconds per run, and it does not matter much if
a file is missing. The format has not changed, and existing files can still be used.

The contact part of the two-body current is exactly proportional to the density times the usual
gamow-teller operator, and can be computed cheaply using the one-body external field routines.
Therefore, to provide the most flexibility, only the finite-range part of the current is calculated
and stored in the .tbc file (c3, c4 and P terms). The contact term is 
re-computed using the one-body routine every execution.

The finite range mean field matrix is split into 6 pieces: a c3, c4, and P piece for direct
and exchange. They are stored with the LECs stripped off, such that when the .tbc file is read
any new set of LECs from the namelist can be applied. (Files made with c3 = 0 or
c4 = -1/4 before December 29, 2026 contain NaN and should be deleted.)

If the pairing field is requested, the c3, c4 (and P) pieces of Delta(+) and Delta(-) are added
to the file. A file with the pairing field can also be used for calculations without it. A file
without the pairing field cannot be used for calculations with it: every pnFAM run would then
calculate the two-body current again.

P terms (two_body_current_usep)
------------------------
These are the terms of the current with the nucleon momenta p1 and p2, which are neglected by
default. Before December 2026 they had the wrong overall sign in this code (compare Eqs. A5, 23
and 28 of Park et al., PRC 67, 055206 (2003); 22 and 27 in the preprint). This affected only calculations with
`two_body_current_usep = .true.`. A .tbc file from such a calculation is not used for the P terms
anymore: it is calculated again if the P terms are requested, and otherwise they are ignored.

For K = -1, one of the P terms had a second sign error (in the radial matrix elements of p-d+).
K = 0 and K = +1 were not affected by that.

Their effect is small. For 150Sn and 162Gd with 10 shells, they change the total quenching factor by
about +0.2 % and the strength at 4 to 12 MeV by up to about 2 %.

Approximation schemes
-----------------------
We have also included some approximations to the two body currents to compare with the full
calcualtion. The first scheme uses nuclear matter to reduce the current to an effective one-body
operator. We have implemented the result for symmetric and isospin-asymmetric nuclear matter, both
of which result in density dependent functions mulitplying the usual gamow-teller operator. The
expressions are implmenented for zero momentum transfer (valid for beta decay) and zero total
momentum. More general expressions exist for non-zero total momentum but are not implemented.

We have also added the density matrix expansion (DME) for the current, which expresses
the two-body current as an expansion in derivatives of the one-body density matrices (and so is
itself an effective one body operator). So far we have implemented the following terms:

- Direct: LO(only contact is non-zero), NLO(is zero), N2LO, N3LO(is zero), N4LO
- Exchange: LO

Parallelization
-----------------------
The full FAM 2BC uses openMP, but it no longer needs many threads: the settings for the FAM energy points
(see README_performance.md) are fine. As the number of oscillator shells becomes large, the openMP stack
size must be increased to avoid segmentation faults. The slurm settings below were used for a 16 shell
calculation with the older method:
"""
#!/bin/bash
#SBATCH -p example_queue
#SBATCH -J example_jobname
#SBATCH -o slurm_%A.out
#SBATCH -t 0-04:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=44
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
export OMP_NUM_THREADS=44
export OMP_STACKSIZE=256m
export OMP_DYNAMIC=false
export OMP_PROC_BIND=true
export OMP_WAIT_POLICY=active
ulimit -s unlimited
./pnfam_main.x GT-K0.in
"""
