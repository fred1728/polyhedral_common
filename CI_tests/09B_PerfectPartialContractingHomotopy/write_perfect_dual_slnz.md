# Export a perfect dual SL(n,Z) complex to HAP

Run GAP from `CI_tests/09B_PerfectContractingHomotopy`:

```gap
Read("write_perfect_dual_slnz.g");
WritePerfectDualSLNZ(4,"SL4ZperfectDual");
```

This writes a standalone GAP data file, with no extension, in the current
directory. The return value is a small record containing the filename, rank,
and cell counts. It does not construct a `HapNonFreeResolution`, call
`FreeGResolution`, or compute a contracting homotopy. Existing output files
are rejected rather than overwritten.

To write directly into the active HAP package's `Gcomplexes` directory instead:

```gap
Read("write_perfect_dual_slnz.g");
folder := DirectoriesPackageLibrary("hap","lib/Perturbations/Gcomplexes")[1];
WritePerfectDualSLNZ(4,Filename(folder,"SL4ZperfectDual"));
```

Alternatively, copy the locally generated file to
`~/gap/pkg/hap/lib/Perturbations/Gcomplexes/SL4ZperfectDual`.
Use a new filename; do not overwrite HAP's supplied complexes.

In a fresh GAP session, only HAP is needed:

```gap
LoadPackage("hap");
K4 := ContractibleGcomplex("SL4ZperfectDual");
F4 := FreeGResolution(K4,5);
CK4 := TensorWithIntegers(F4);
```

The loaded complex uses HAP's usual length and action conventions. Generation
and loading do not perform the expensive free resolutions of the finite cell
stabilizers. Those are still needed when `FreeGResolution` is called; exporting
does not remove that cost for SL(4,Z).

## Data and mathematics

The exporter uses a shared cached PERFCOMP backend for orbit counts, cell
representatives, stabilizers, and primal upper incidences. It shares the
existing scripts' tangent-space orientations and signed dual-boundary
calculation through `PerfectDualGLNZCellData` in `perfect_dual_slnz_common.g`.
The provider is `PerfectDualSLNZCachedData` in
`perfect_dual_slnz_cached.g`, also used by `PerfectDualSLNZ`.

The index-two restriction from GL(n,Z) to SL(n,Z) is done directly on cell
records. A GL orbit splits into two SL orbits exactly when its stabilizer
contains no determinant-minus-one element. The SL stabilizers are the kernels
of determinant, conjugated for the reflected representatives. Boundary
translations are rewritten into SL with the stabilizer orientation signs.
This path does not instantiate either a GL or an SL HAP complex and does not
load the external `restrict_nonfree.g` utility.

For every cell, the file contains:

- `TheMatrixStab`: its SL stabilizer, given by integer matrix generators.
- `TheRotSubgroup`: the kernel of its tangent orientation character. This
  means orientation-preserving, not necessarily pointwise-fixing.
- `BoundaryImage`: parallel lists `ListIFace`, `ListSign`, and `ListElt`.
  Face indices are 1-based within the preceding degree. Signs are ±1;
  repeated incidences remain separate terms.

The file sets `HAP_GCOMPLEX_SETUP := [false]`, because its boundary matrices
already act on the left, by Q -> g Q g^t. HAP must not invert them again.
It assigns `HAP_GCOMPLEX_LIST` and marks the finite matrix stabilizers and
rotation subgroups as finite. Everything needed to load the data is in the
file: the consumer needs no PERFCOMP executable, exporter, or local helper.
The file contains the actual geometric degrees, including vertices with empty
boundaries. HAP itself supplies its standard recorded length of at least 1000.

## Validation and limits

Ranks 2, 3, and 4 are tested by loading the exported files with the real
`ContractibleGcomplex` function in a temporary HAP installation. Every
stabilizer and its orientation character, and every signed boundary, is
compared with the existing constructor. Rank 2 and 3 also run
`TensorWithIntegers(FreeGResolution(K,5))` and check homology through degree 4.
No rank-4 free-resolution performance claim is made.

Run the tests without changing your installed HAP files:

```sh
python3 TestPerfectDualExport.py --gap-root "$HOME/gap;/opt/gap-4.15.1"
```

The runner defaults to the HAP source at `$HOME/gap/pkg/hap`; use `--hap-dir`
for another installation. It makes a temporary package directory and runs
`TestPerfectDualExport.g` there. The normal in-memory constructors have
separate structural and free-resolution regression tests.

Generation still requires full PERFCOMP enumeration. Each export shares one
private enumeration cache across queries, batches stabilizer queries by degree,
and fetches cells and upper incidences together. Higher-rank running times are
not established. All cell data is computed before opening the
output file. `SetInfoLevel(InfoPerfectDualSLNZ,1)` enables the completion message.
