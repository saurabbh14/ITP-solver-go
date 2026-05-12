package solver

import (
	"fmt"
	"log"
	"math"
	"os"
	
	"itp-solver-go/src/internal/config"
	"itp-solver-go/src/internal/fft"
	"itp-solver-go/src/internal/grid"
	"itp-solver-go/src/internal/physics"
)

func RunScanITP(cfg *config.Config, outputPath *string, fftThreads int) {
	R0 := cfg.ScanParams.RStart
	REnd := cfg.ScanParams.REnd
	NR := cfg.ScanParams.NR
	grid := grid.New2D(-102.4, 102.4, R0, REnd, 1024, NR)
	grid.SetupSpatial()
	grid.SetupMomentum()

	fmt.Println("_________________________")
	fmt.Println("Parameters")
	fmt.Println("_________________________")
	fmt.Printf("H2+: ITP Scan\n")
	fmt.Printf("Electronic grid\n")
	fmt.Printf("x0 = %.6f a.u., xend = %.6f a.u.\n", grid.X0, grid.XEnd)
	fmt.Printf("dx = %.6f a.u.\n", grid.DX)
	fmt.Printf("dpx = %.6f a.u.\n", grid.DPX)
	fmt.Printf("Nuclear grid\n")
	fmt.Printf("R0 = %.6f a.u., Rend = %.6f a.u.\n", grid.R0, grid.REnd)
	fmt.Printf("dR = %.6f a.u.\n", grid.DR)
	fmt.Printf("dpR = %.6f a.u.\n", grid.DPR)
	fmt.Printf("Reduced mass = %.6f a.u.\n", physics.MReduced)
	fmt.Printf("Effective mass = %.6f a.u.\n", physics.MEff)

	f := fft.NewFFTW(grid.Nx, fftThreads)
	defer f.FFTWDestroyPlans()
	
	file, err := os.Create(*outputPath)
	if err != nil {
		log.Fatalf("Unable to create output file: %v", err)
	}
	defer file.Close()
	for i := 0; i < grid.NR; i++ {
		grid.ComputePotential(grid.R[i], cfg.ScanParams.ZEff[i], cfg.ScanParams.Alpha2[i], cfg.Frame)
		
		energy, err := RunImaginaryTime(&grid.Grid, grid.R[i], grid.Potx, f)

		if err != nil {
			log.Fatalf("solver error: %v", err)
		}
	
		fmt.Fprintf(file, "%f %f\n", grid.R[i], energy)

		if math.Mod(float64(i), 50) == 0 {
			fmt.Printf("R = %.6f a.u., Energy = %f a.u.\n", grid.R[i], energy)
		}
	}
}