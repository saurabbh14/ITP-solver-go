# ITP-solver-go

A Go translation of the Fortran ITP solver.

## Build and run

```bash
go build -o itp-solver-go src/main.go
./src/itp-solver -input param.in -output eigen-energy.out
```

## Notes

- The solver reads `param.in` with three numeric values: `R_fix`, `Z_eff`, and `alpha^2`, and calcuclation mode `Calc_mode`, which choose the normal lab frame calcuation (`Lab`) or Kramers-Henneberger calculations (`KH`).

## Output
- Input parameters and grid information on the CLI.
- Ground state Eigen energy file.
- Coulomb potential file.