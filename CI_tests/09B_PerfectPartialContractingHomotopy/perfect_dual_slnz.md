# PERFCOMP dual well-rounded resolution for SL(n,Z)

From `CI_tests/09B_PerfectContractingHomotopy`, with HAP installed:

```gap
Read("perfect_dual_slnz.g");
R := PerfectDualSLNZ(3);
List([0..R!.cellDimension], R!.dimension);   # [ 1, 1, 2, 1 ]
R!.boundary(1,1);
R!.stabilizer(1,1);
R!.homotopy;                         # fail
```

This returns a `HapNonFreeResolution`, without a contracting homotopy (`R!.homotopy = fail`). It is a resolution by oriented cell modules with finite
stabilizers, **not a free resolution**. It retains orientation-reversing
stabilizers through `action`; it does not discard their cells.

## Dependencies

The script loads this repository's `CI_tests/common.g` and `access_points.g`
if needed, and preserves the caller's `OnBreak` handler. It uses the newest
`PERF_SerialPerfectComputation` executable found by `GetBinaryFilename`.
It reuses `~/bruhattits/restrict_nonfree.g`; alternatively, load the function
`RestrictNonFreeResolution` yourself before reading the script.

On the development machine, the default GAP package search path fails to load
HAP because it finds an unbuilt `nq`. The working invocation is:

```sh
gap -q -l '/home/frederik/gap;/opt/gap-4.15.1'
```

No package installations or changes to those external files are made.

## The complex and its conventions

The dual cell labelled by a vector configuration `EXT` is the bounded face

```
{ Q symmetric positive definite :
    v Q v^t = 1 for v in EXT,
    w Q w^t >= 1 for every nonzero integral w }.
```

The well-rounded condition is `RankMat(EXT)=n`. These cells form the
well-rounded retract (normalized to minimum 1), with dimension `n(n-1)/2`.
For the deformation-retract background, see
[Ash and McConnell, Cohomology at infinity and the well-rounded retract](https://arxiv.org/abs/math/9611220).

PERFCOMP's index is the **dual cell dimension**. A perfect form is a vertex
in degree 0. Primal upper incidences become dual boundary incidences:
`boundary(d,...)` lands in degree `d-1`. The script does not forward the
primal `PERFCOMP_chain_boundary` or `PERFCOMP_chain_contracting_homotopy`.
The latter fills primal cycles and has the wrong grading for this resolution.

The left action used by HAP is

```
g . Q   = g Q g^t,
g . EXT = EXT g^-1.
```

A backend right-action matrix `M` consequently becomes the HAP element
`M^-1`. Tangent orientations are computed in the space of symmetric matrices.
Facet incidence signs use the outward-normal-first convention. Stabilizer
orientation characters are computed on the dual tangent space, not on the
primal cone.

`RestrictNonFreeResolution` handles determinant-one stabilizers and the
possible splitting of a GL orbit into two SL orbits. The ambient group has
an exact membership test: integral square matrices of determinant 1.

## HAP interface

* `R!.dimension(d)` is the number of SL cell orbits in degree `d`.
* `R!.cellDimension` is the geometric dimension n(n-1)/2.
  `Length(R)` defaults to at least 1000, including the zero modules above it.
* `R!.boundary(d,k)` accepts a signed, 1-based cell index. Its terms are
  `[signedCellIndex, groupElementIndex]`, with matrices in `R!.elts`.
* `R!.stabilizer(d,k)` is the cell stabilizer in SL(n,Z).
* `R!.action(d,k,j)` agrees with the tangent orientation character on
  the cell stabilizer. For other elements it extends that character using
  HAP's canonical right-coset representatives, as required by
  `FreeGResolution` and its induced stabilizer contracting homotopies.
  It does not compare tangent spaces of two different cells.
* `R!.homotopy` is `fail`. HAP operations requiring a contracting homotopy
  cannot use this object directly. No cycle-filling routine is installed.
  As in the example, `boundary(0,k)=[]`; the augmentation is separately
  understood to send every vertex to 1.
* `R!.cellRepresentatives(d)` returns the SL representatives as vector matrices.
* `R!.chainBoundary(d,word)` computes and simplifies the boundary of a word.
* `R!.normalForm(d,word)` returns `[internalCellID, coefficient]` pairs for
  comparison and zero testing. These IDs are private to the object and are
  **not** HAP orbit indices. Empty output means the chain is zero.

## Cost and limits

There is no rank-specific cutoff: the constructor accepts any integer `n>=2`,
including 6 and 7. This does **not** establish practical performance at those
ranks. The backend enumerates the full well-rounded complex, even when the
caller only wants low degrees. Its serialized enumeration is cached in a
private temporary directory; GAP loads cell levels and their incidences lazily.

Validation is limited to ranks 2 through 4. Higher-rank performance is not established.

`R!.perfcompDirectory` gives the private directory containing the cache and
latest query/log.
`SetInfoLevel(InfoPerfectDualSLNZ,1)` enables backend progress messages. A backend failure reports the log filename. Do not delete
this directory while using the object.

## Validation

Run:

```sh
gap -q -l '/home/frederik/gap;/opt/gap-4.15.1' TestPerfectDualSLNZ.g
```

The tests use the actual PERFCOMP executable and cover ranks 2, 3, and 4.
They check full rank, geometric facet containment, determinant-one stabilizers,
orientation relations, stabilizer compatibility of the boundary, augmentation,
and boundary squared on every cell representative and four group translates.
They also check that the homotopy field is `fail`.
The test driver exits GAP when finished.

Expected SL orbit counts by degree:

* n=2: `[1,1]`
* n=3: `[1,1,2,1]`
* n=4: `[2,2,2,4,4,3,1]`

## Version using the public GAP wrappers

```gap
Read("perfect_dual_slnz_wrappers.g");
R := PerfectDualSLNZWrappers(3);
List([0..R!.cellDimension], R!.dimension);   # [ 1, 1, 2, 1 ]
R!.boundary(1,1);
R!.stabilizer(1,1);
```

The new script explicitly calls `PERFCOMP_list_number_orbit`,
`PERFCOMP_get_cells`, `PERFCOMP_stabilizer` (once per representative), and
`PERFCOMP_get_upper_cells`. Upper incidences give the boundary faces of the
**dual** cells. `PERFCOMP_chain_boundary` computes the primal boundary;
using it directly would produce a different complex.

Both constructors use `perfect_dual_slnz_common.g` for dual orientation signs,
stabilizer actions, restriction to SL, and HAP chain operations. This keeps
the mathematical construction identical without duplicating it. The original
`perfect_dual_slnz.g` retains its cached backend interface.

The wrapper version has the same HAP interface and still has
`R!.homotopy = fail`. It exposes `R!.perfcompDescription`, but no
`R!.perfcompDirectory`: temporary files belong to the wrappers. At present,
the wrappers disable the enumeration cache and request the backend's primal
contracting homotopy on every call, so this version can be substantially
slower. Its shared constructor remembers already-loaded degrees.

Run the same rank 2–4 structural checks for this version with:

```sh
gap -q -l '/home/frederik/gap;/opt/gap-4.15.1' TestPerfectDualSLNZWrappers.g
```

## Free resolutions and integral homology

In a fresh GAP session:

```gap
Read("perfect_dual_slnz_wrappers.g");
K3 := PerfectDualSLNZWrappers(3);
F := FreeGResolution(K3,5);
CK := TensorWithIntegers(F);
HK := List([0..4],i -> Homology(CK,i));
# [ [ 0 ], [ ], [ 2, 2 ], [ 12, 12 ], [ 2 ] ]
```

The cached constructor works the same way: `PerfectDualSLNZ(3)`. To load a changed common
file in an existing session, explicitly read `perfect_dual_slnz_common.g`
and rebuild the nonfree and free resolutions; existing objects retain their
old function closures.

HAP's `FreeGResolution(K3,N)` caps its output length at `Length(K3)`.
Like HAP's `ContractibleGcomplex("SL3Zs")`, both constructors now record
length `Maximum(1000,n(n-1)/2)` by default and return zero cell dimensions
above the geometric dimension. Thus the usual one-argument constructor
works directly with the unchanged `FreeGResolution(K3,5)`.
`R!.cellDimension` records the actual geometric dimension; `Length(R)`
records how far the resolution is made available to HAP. No extra geometric
cells are added. Resolving the finite cell stabilizers supplies free
generators in the higher degrees.

An optional second constructor argument overrides the recorded length
(with a minimum of the geometric dimension), including lengths above 1000.
The earlier `PerfectDualFreeResolution` helper remains for compatibility;
it is unnecessary for the usual HAP workflow.
To compute homology through degree m, request at least m+1, since H_m
needs the incoming differential from degree m+1. The top degree of a
truncated chain complex must not be used as the group's homology there.

The absence of a cellular contracting homotopy does not prevent this
conversion: HAP uses contracting homotopies of the finite stabilizer
resolutions. The returned free resolution still has no contracting homotopy.

`TestPerfectDualFreeResolution.g` checks the extended orientation character,
free-resolution length, and boundary squared over the full integral group
ring (before tensoring). It tests SL(2,Z) through free degree 5 and SL(3,Z)
through free degree 7, and exercises the wrapper constructor through degree 5.
It also checks SL(2,Z)'s integral homology and the direct `FreeGResolution`
call that originally exposed the action error.

## Projective SL(n,Z[1/p]) resolutions

Build the `PERF_DualPerfectComputation` CMake target. From this directory,
use HAP with `BruhatTitsBuildingSL`, `RestrictNonFreeResolution`, and
`ConjugateNonFreeResolution`.

```gap
Read("perfect_dual_slnz1p.g");
P := SLnZ1pProjectiveResolution(3,2);;
List([0..Length(P)], P!.dimension);  # [ 3, 9, 18, 24, 18, 6 ]
P!.boundary(2, 1);
Homology(P, 5);                     # [ 0 ]
```

The arguments are the matrix size `n >= 2` and the prime `p`. The original
`SL3Z1pProjectiveResolution(p)` still calls `SLnZ1pProjectiveResolution(3,p)`.
The length is the sum of the building dimension `n-1` and the well-rounded
complex dimension `n*(n-1)/2`.

| `P!.rank` | `Length(P)` | `P!.coefficientRing` |
|---|---|---|
| 2 | 2 | Z[1/6] |
| 3 | 5 | Z[1/6] |
| 4 | 9 | Z[1/30] |

The coefficient ring inverts all primes up to `n+1`. A rational matrix of
prime order `l` has the cyclotomic polynomial of degree `l-1` as a factor
of its characteristic polynomial, so `l-1 <= n`. By Cauchy's theorem
this covers every prime divisor of a finite stabilizer order.
In rank four, a vertex stabilizer of the dual complex in SL(4,Z) has order
120. The averaging step needs 5 to be invertible as well as 2 and 3.
The prime `P!.prime` controls the building and the group independently of
the coefficient ring.

The first dual query for a given rank starts a local C++ process in
`serve` mode. It keeps the perfect complex and previously computed dual
boundaries in memory. All resolutions of that rank share the process
within a GAP session, including resolutions for different primes.
Individual cycle fillings are still solved on demand. GAP also keeps the
exported complex and returns a fresh copy from `C.complex()`.

To release the cache before quitting GAP, call `C.close()` on a
`PerfectDualCycleLift` object of that rank. The next query starts a
new process. The standalone command-line operations remain available.

`P` resolves the trivial module over `R[SL(n,Z[1/p])]` for the displayed
coefficient ring `R`. Each orbit in degree `d` represents an
oriented module induced from the finite group `P!.stabilizer(d,k)`. The
differential combines the vertical dual boundary, the lifted building boundary,
and corrections up to building degree `n-1`. GAP prepares the orbit tables
one degree at a time and computes individual boundaries on demand.
`P!.validate()` forces all boundaries and checks their squares and stabilizer
equivariance over the full group ring.

Filtering by building degree gives the induced stabilizer resolutions as
columns. Their vertical homology lies in vertical degree zero, where the
induced differential is the building boundary. Contractibility of the
building gives exactness after augmentation. The finite stabilizer orders
are units in the coefficient ring, so each oriented induced module is
projective.

Boundary terms have the form `rec(orbit := k, eltIndex := j, coefficient := a)`
for coefficient `a` times the translate of orbit `k` by `P!.elts[j]`.
`P!.elementIndex(g)` registers a
matrix so it can be used in a term. `P!.chainBoundary(d, word)` applies
the differential to a word and returns the augmentation in degree zero.
`P!.normalForm(d, word)` combines terms using the oriented stabilizer
relations.
`P!.component(k,d,i)` gives the part of the boundary of orbit `i` that
lowers the building degree by `k`.

The explicit coefficient in each term records the stabilizer averages.
Use `Homology(P,d)` for homology with trivial coefficients in `R`.
Its invariant factors use `0` for a free summand and retain torsion
prime to 6 in ranks 2 and 3, or prime to 30 in rank 4.
`TestSL3Z1pProjectiveResolution.g` exercises the full rank-three resolution
for `p=2`. `TestSLnZ1pProjectiveResolution.g` checks rank two at `p=2,3`
and selected rank-four boundaries at `p=2`. For the extended rank-four
check, set `PerfectDualTestChamber := true;` before reading the test file.
Computing the third correction for one chamber can take several minutes.
Higher-degree lifts can be expensive as the input cycles grow, particularly
in rank four. Ranks above four are untested. The native executable accepts
`--rank N` before the operation and defaults to rank three.

## Exporting a HAP complex file

`write_perfect_dual_slnz.g` provides `WritePerfectDualSLNZ(n,filename)`.
It writes the same oriented cell data in HAP's `Gcomplexes` format, directly
from the public wrappers and shared geometry, without constructing a HAP
complex or resolution. See `write_perfect_dual_slnz.md` for installation and
`ContractibleGcomplex` usage.
