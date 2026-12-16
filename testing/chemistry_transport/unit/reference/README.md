# Reference code for one unit test

`cu_ntiedtke_ctrans.F90` is Laura Fowler's (NCAR MMM) convective transport of
chemical species for new Tiedtke, the IFS `cuctracer`, unmodified:

- repository: `https://github.com/PACE-DAAQ/MMM-physics` (the fork that
  MPAS-GOCART2G uses);
- commit: `cde3988eed3bfd6be382e0efbd9aca79999ac918` (2025-07-07);
- path: `cu_ntiedtke_ctrans.F90`;
- SHA-256: `833666d76b3159225cb9a7f0e90ea139de779838b8c9beae7f45179d72035453`.

It was written with `git show cde3988:cu_ntiedtke_ctrans.F90`, and its bytes
are those of that commit. Do not edit it.

`run_unit_tests.sh` compiles it for `test_cu_ctracer_reference` only, after
the production sources it uses (`ccpp_kind_types` and the patched
`cu_ntiedtke.F90`, which holds `cu_ntiedtke_common`). It is not part of the
model and is not built with it.

The test's agreement between the routine and the Python variant that
reproduces it (within 1e-12 of the largest tendency) relies on the flags the
runner takes from `.build_opts.atmosphere`, which include `-fdefault-real-8`:
the routine writes its literals without a kind (`1.`, `0.8`, `0.1` and
others), and that flag makes them double precision. Built without it, those
literals are single precision and the agreement does not hold.

`LICENSE` is the repository's license at that commit, also unmodified
(BSD 3-Clause, Copyright (c) 2022, National Center for Atmospheric Research;
SHA-256 `9d2069d8044bae830547a3f389a87f6a9bc780a67dd4e8e08d69f347f4132cac`).
