package main

import (
	"flag"
	"fmt"
	"log"
	"os"
	"time"

	"itp-solver-go/src/internal/config"
	"itp-solver-go/src/internal/grid"
	"itp-solver-go/src/internal/physics"
	"itp-solver-go/src/internal/solver"
)

func main() {
	inputPath := flag.String("input", "param.in", "path to parameter file")
	outputPath := flag.String("output", "eigen-energy.out", "path to output eigenenergy file")
	flag.Parse()

	cfg, err := config.LoadParamIn(*inputPath)
	if err != nil {
		log.Fatalf("could not load %s: %v", *inputPath, err)
	}

	grid := grid.New(-102.4, 102.4, 1024)
	grid.SetupSpatial()
	grid.SetupMomentum()
	grid.ComputePotential(cfg)
	grid.PrintPotential(cfg)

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

	start := time.Now()
	energy, err := solver.RunImaginaryTime(grid, cfg.RFix)
	elapsed := time.Since(start)
	if err != nil {
		log.Fatalf("solver error: %v", err)
	}

	if err := os.WriteFile(*outputPath, []byte(fmt.Sprintf("%.12g\n", energy)), 0o644); err != nil {
		log.Fatalf("could not write output: %v", err)
	}

	fmt.Printf("Run time = %.6f seconds\n", elapsed.Seconds())
}
