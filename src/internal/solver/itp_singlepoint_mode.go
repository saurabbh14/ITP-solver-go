package solver

import (
	"fmt"
	"log"
	"os"

	"itp-solver-go/src/internal/config"
	"itp-solver-go/src/internal/fft"
	"itp-solver-go/src/internal/grid"
	"itp-solver-go/src/internal/physics"
)

func RunSinglePointITP(cfg *config.Config, outputPath *string, fftThreads int) {
	grid := grid.New(-102.4, 102.4, 1024)
	grid.SetupSpatial()
	grid.SetupMomentum()

	fmt.Println("_________________________")
	fmt.Println("Parameters")
	fmt.Println("_________________________")
	fmt.Printf("H2+: Fixed distance between nuclei = %.6f a.u.\n", cfg.RFix)
	fmt.Printf("Electronic grid dx = %.6f a.u.\n", grid.DX)
	fmt.Printf("dpx = %.6f a.u.\n", grid.DPX)
	fmt.Printf("Z_eff = %.6f\n", cfg.ZEff)
	fmt.Printf("alpha^2 = %.6f\n", cfg.Alpha2)
	fmt.Printf("Reduced mass = %.6f a.u.\n", physics.MReduced)
	fmt.Printf("Effective mass = %.6f a.u.\n", physics.MEff)

	f := fft.NewFFTW(grid.Nx, fftThreads)
	defer f.FFTWDestroyPlans()

	file, err := os.Create(*outputPath)
	if err != nil {
		log.Fatalf("Unable to create output file: %v", err)
	}
	defer file.Close()
	
	grid.ComputePotential(cfg.RFix, cfg.ZEff, cfg.Alpha2, cfg.Frame)
	grid.PrintPotential(*cfg, cfg.RFix)
	energy, err := RunImaginaryTime(grid, cfg.RFix, grid.Potx, f)

	if err != nil {
		log.Fatalf("solver error: %v", err)
	}
	
	fmt.Fprintf(file, "%f %f\n", cfg.RFix, energy)
}