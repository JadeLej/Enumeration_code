# OMARS Weighing-Design Enumeration

Reference implementation of the construction of large orthogonal minimally aliased response surface (OMARS) designs by enumeration and combination of weighing designs, the method introduced in Lejeune Herman and Goos, "Constructing large orthogonal minimally aliased response surface designs through enumeration and combination of weighing designs" (Statistics and Computing, in press).

The engine enumerates balanced weighing designs column by column, reduces them to non-isomorphic representatives with a VF2 graph-isomorphism test, and combines small weighing designs into larger ones. Folding a weighing design `W` over into `[W; -W]` yields an OMARS design. Candidate designs are ranked by the geometric-mean (GM) aliasing criterion over the interaction-interaction (II), interaction-quadratic (IQ) and quadratic-quadratic (QQ) correlation blocks.

## Code

Enumeration engine

* `Enum_WM_results_VF2.c`: single-file C engine. Generates balanced columns, enumerates weighing designs, reduces them to non-isomorphic representatives (igraph VF2), combines small designs into larger ones, and ranks designs by the GM criterion. Parallelised with OpenMP. Each stage writes its catalogue to its own folder and the next stage reads it.

Validation

* `validate_partial_m16.py`: checks that partial enumeration keeps the best designs. For m = 16 it ranks the full catalogue and the partial catalogue by the lexicographic GM triple, then confirms by a full column-permutation-and-sign isomorphism test that every top-ranked full-catalogue design is recovered from the partial catalogue.

Comparison with definitive screening designs

* `dsd_omars_comparison.py`: D-, A- and G-efficiencies and II/IQ/QQ correlation summaries for OMARS designs against Paley-based definitive screening designs (DSDs), for the main-effects-plus-quadratics model (small cases) and the full second-order model.
* `dsd_omars_large.py`: the same comparison at n = 96 for k = 4, 6, 8 under the full second-order model, with a compact summary table.

Scalability

* `measure_memory.sh`: compiles an instrumented build and reports peak memory per (m, z) cell for a single enumeration step.

## Requirements

C engine: a C/C++ compiler with OpenMP (g++) and the igraph C library, for example installed through vcpkg under `vcpkg/installed/x64-linux`.

Analysis scripts: Python 3.9 or newer with NumPy.

```
pip install numpy
```

## Build

```
bash build.sh
```

This produces the `enum` executable. Adjust `VCPKG_PATH` in `build.sh` for a different igraph location.

## Enumerate

`enum` reads its parameters from standard input, one per line. The three stages form a pipeline, each reading the folder written by the previous one. The engine creates each design's own subfolder but not the top-level folders, so create them once before the first run:
```
mkdir -p Enum_Weighing_Designs Enum_Weighing_Designs_iso Enum_Weighing_Designs_BWM_iso
```
Enumerate weighing designs, writing `Enum_Weighing_Designs/`. Fields: mode, total (0) or partial (1), percentage to keep, minimum m, maximum m, number of zeros per column, z. The example below produces the m = 16 catalogue (weight 14, up to 6 columns) used by the validation script.

```
printf 'enum\n0\n100\n16\n16\n2\n6\n' | ./enum
```

Reduce to non-isomorphic representatives, reading `Enum_Weighing_Designs/` and writing `Enum_Weighing_Designs_iso/`. Fields: mode, m, number of zeros per column.

```
printf 'iso\n16\n2\n' | ./enum
```

Combine small weighing designs into larger ones, reading `Enum_Weighing_Designs_iso/` and writing `Enum_Weighing_Designs_BWM_iso/`. Fields: mode, m1, m2, number of zeros in part 1, number of zeros in part 2, z. The example below combines two 24-row designs into the 48-row designs whose fold-over gives the n = 96 designs in the paper.

```
printf 'bigWDs\n24\n24\n2\n2\n7\n' | ./enum
```

For partial enumeration pass `1` at the second prompt and the percentage to keep at the third; the validation catalogue was produced at 2%, 5% and 10%.

## Catalogue parameters

Each catalogue folder is named `W_D_rows(m)_weight(w)_columns(z)`: `m` rows, `w` nonzero entries per column (so `m - w` zeros per column), and `z` columns. Columns are balanced, so `w` is even. The scripts in this repository read:

| Script | Catalogue(s) |
|---|---|
| `validate_partial_m16.py` | `Enum_Weighing_Designs/`: m = 16, w = 14, z = 6, and its 2%, 5%, 10% partial catalogues |
| `dsd_omars_comparison.py` | `Enum_Weighing_Designs_iso/`: m in {6, 8, 10, 12}, w = m - 2, z = m; `Enum_Weighing_Designs_BWM_iso/`: m = 48, w = 44, z in {8, 12} |
| `dsd_omars_large.py` | `Enum_Weighing_Designs_BWM_iso/`: m = 48, w = 44, z in {4, 6, 8} |

## Compare and validate

With the catalogue folders present in the working directory:

```
python validate_partial_m16.py
python dsd_omars_comparison.py
python dsd_omars_large.py
```

## Data

The design catalogues (`Enum_Weighing_Designs/`, `Enum_Weighing_Designs_iso/`, `Enum_Weighing_Designs_BWM_iso/`) are not distributed with this repository. Regenerate them by running the enumeration stages above in order (`enum`, then `iso`, then `bigWDs`); each stage writes the folder read by the next and by the analysis scripts.

## Reference

If you use this code, please cite:

Lejeune Herman, J., and Goos, P. Constructing large orthogonal minimally aliased response surface designs through enumeration and combination of weighing designs. *Statistics and Computing* (in press).

Preprint: arXiv:2608.04814. <https://arxiv.org/abs/2608.04814>


