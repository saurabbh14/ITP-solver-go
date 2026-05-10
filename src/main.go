package main

import (
	"flag"
	"fmt"
	"log"
	"time"

	"itp-solver-go/src/internal/config"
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
	start := time.Now()

	switch cfg.ITPAt {
	case config.SinglePoint:
		solver.RunSinglePointITP(&cfg, outputPath)
	case config.Scan:
		solver.RunScanITP(&cfg, outputPath)
	}
	elapsed := time.Since(start)
	fmt.Printf("Run time = %.6f seconds\n", elapsed.Seconds())
}
