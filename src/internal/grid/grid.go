package grid

import (
	"fmt"
	"itp-solver-go/src/internal/config"
	"math"
	"os"
)

// Axis is a 1D coordinate axis paired with its momentum dual.
type Axis struct {
	N     int
	Start float64
	End   float64
	DX    float64
	DP    float64
	X     []float64 // coordinate values
	P     []float64 // momentum values (FFT ordering)
}

func NewAxis(start, end float64, n int) *Axis {
	return &Axis{
		N:     n,
		Start: start,
		End:   end,
		X:     make([]float64, n),
		P:     make([]float64, n),
	}
}

// SetupSpatial fills X with evenly spaced coordinates and computes DX, DP.
func (a *Axis) SetupSpatial() {
	a.DX = (a.End - a.Start) / float64(a.N-1)
	for i := range a.X {
		a.X[i] = a.Start + float64(i)*a.DX
	}
	a.DP = 2.0 * math.Pi / (a.DX * float64(a.N))
}

// SetupMomentum fills P with the standard discrete Fourier-space ordering
// (positive frequencies followed by negative ones). Requires SetupSpatial first.
func (a *Axis) SetupMomentum() {
	half := a.N / 2
	for i := range a.P {
		if i < half {
			a.P[i] = float64(i) * a.DP
		} else {
			a.P[i] = -float64(a.N-i) * a.DP
		}
	}
}

// Default parameters for the time-independent Kramers–Henneberger
// (high-intensity, high-frequency) potential.
const (
	khOmega  = 0.2
	khAlpha0 = 2.5
	khDt     = 0.005
)

// Grid is a 1D Axis with an associated softcore potential.
type Grid struct {
	*Axis
	DT      float64
	Nstates int
	Pot     []float64
}

func New(x0, xend float64, nx int) *Grid {
	return &Grid{
		Axis:    NewAxis(x0, xend, nx),
		DT:      khDt,
		Nstates: 1,
		Pot:     make([]float64, nx),
	}
}

// ComputePotential fills Pot using cfg.RFix as the internuclear separation.
func (g *Grid) ComputePotential(cfg config.Config) {
	g.ComputePotentialAt(cfg, cfg.RFix)
}

// ComputePotentialAt fills Pot for an explicit internuclear separation R.
func (g *Grid) ComputePotentialAt(cfg config.Config, R float64) {
	halfR := R * 0.5
	switch cfg.Mode {
	case "Lab":
		computeLabPotential(g.Pot, g.X, halfR, cfg.ZEff, cfg.Alpha2)
	case "KH":
		computeKHPotential(g.Pot, g.X, halfR, cfg.ZEff, cfg.Alpha2, g.DT)
	}
}

// PrintPotential writes the potential to a file named after the mode.
func (g *Grid) PrintPotential(cfg config.Config) error {
	filename := fmt.Sprintf("potential_%v.dat", cfg.Mode)
	file, err := os.Create(filename)
	if err != nil {
		return fmt.Errorf("create potential file %q: %w", filename, err)
	}
	defer func(file *os.File) {
		err := file.Close()
		if err != nil {
			panic(err)
		}
	}(file)

	for i, x := range g.X {
		if _, err := fmt.Fprintf(file, "%f %f\n", x, g.Pot[i]); err != nil {
			return fmt.Errorf("write to %q: %w", filename, err)
		}
	}
	fmt.Println("Potential written to", filename)
	return nil
}

// --- shared potential kernels ---

func computeLabPotential(pot, x []float64, halfR, z, alpha2 float64) {
	for i, xi := range x {
		dx1 := xi - halfR
		dx2 := xi + halfR
		pot[i] = -z/math.Sqrt(dx1*dx1+alpha2) - z/math.Sqrt(dx2*dx2+alpha2)
	}
}

func computeKHPotential(pot, x []float64, halfR, z, alpha2, dt float64) {
	period := 2 * math.Pi / khOmega
	nt := int(period / dt)
	for i, xi := range x {
		var s1, s2 float64
		for t := 0; t < nt; t++ {
			shift := khAlpha0 * math.Cos(khOmega*float64(t)*dt)
			dx1 := xi - halfR + shift
			dx2 := xi + halfR + shift
			s1 += 1.0 / math.Sqrt(dx1*dx1+alpha2)
			s2 += 1.0 / math.Sqrt(dx2*dx2+alpha2)
		}
		pot[i] = -z * (s1 + s2) * dt / period
	}
}
