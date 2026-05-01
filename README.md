# ITP-solver-go

A Go translation of the Fortran ITP solver from the provided `ITP-solver` folder.

## Build and run

```bash
cd /home/saurabh/Saurabh/H2+_KH/ITP-solver-go
go build ./...
./cmd/itp-solver/itp-solver -input param.in -output eigen-energy.out
```

## Notes

- The solver reads `param.in` with three numeric values: `R_fix`, `Z_eff`, and `alpha^2`.
- The implementation uses a self-contained FFT module and modular package layout.
