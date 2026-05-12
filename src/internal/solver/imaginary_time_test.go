package solver

import (
	"math"
	"testing"
	"runtime"

	"itp-solver-go/src/internal/config"
	"itp-solver-go/src/internal/fft"
	"itp-solver-go/src/internal/grid"
)

func TestRunImaginaryTime(t *testing.T) {
	threads := runtime.NumCPU()
    cfg := config.Config{ RFix: 2.0, ZEff: 0.625, Alpha2: 0.277 }
	g := grid.New(-102.4, 102.4, 1024)
	g.SetupSpatial()
	g.SetupMomentum()
	g.ComputePotential(cfg.RFix, cfg.ZEff, cfg.Alpha2, cfg.Frame)
	f := fft.NewFFTW(g.Nx, threads)
	defer f.FFTWDestroyPlans()
	
	energy, err := RunImaginaryTime(g, cfg.RFix, g.Potx, f)
	if err != nil {
		t.Fatalf("Solver error: %v", err)
	}
	expected := -1.1028
	if math.Abs(energy - expected) > 1e-4 {
		t.Errorf("Expected Energy ~ %.4f, got %.6f", expected, energy)
	}
}