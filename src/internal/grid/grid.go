package grid

import (
	"fmt"
	"itp-solver-go/src/internal/config"
	"math"
	"os"
)

// Grid1D is a 1D coordinate axis paired with its momentum dual.
type Grid1D struct {
	nPoints uint32
	rMin    float64
	rMax    float64
	boxLen  float64
	dr      float64
	kMin    float64
	kMax    float64
	kLength float64
	dk      float64
	cutoffE float64

	X []float64 // coordinate values
	P []float64 // momentum values (FFT ordering)
}

func (a *Grid1D) RMin() float64    { return a.rMin }
func (a *Grid1D) RMax() float64    { return a.rMax }
func (a *Grid1D) NPoints() uint32  { return a.nPoints }
func (a *Grid1D) DeltaR() float64  { return a.dr }
func (a *Grid1D) Length() float64  { return a.boxLen }
func (a *Grid1D) DeltaK() float64  { return a.dk }
func (a *Grid1D) KMin() float64    { return a.kMin }
func (a *Grid1D) KMax() float64    { return a.kMax }
func (a *Grid1D) CutoffE() float64 { return a.cutoffE }

func (a *Grid1D) String() string {
	return fmt.Sprintf("RadGrid{rMin: %.6g, rMax: %.6g, nPoints: %d, deltaK: %.6g, CutOffe: %.6g}",
		a.rMin, a.rMax, a.nPoints, a.boxLen, a.cutoffE)
}

func (a *Grid1D) DisplayInfo() {
	fmt.Println("#-------------------------------------------------------------")
	fmt.Println("# Real-Space-grid parameters:")
	fmt.Printf("Real Space - Min:    %8.4g | Max: %8.4g | Dr: %8.4g\n", a.RMin(), a.RMax(), a.DeltaR())
	fmt.Printf("K Space    - Min:    %8.4g | Max: %8.4g | Dk: %8.4g\n", a.KMin(), a.KMax(), a.DeltaK())
	fmt.Printf("Grid       - Length: %8.4g | Points: %5d | Cutoff Energy: %8.4g\n",
		a.Length(), a.NPoints(), a.CutoffE())
	fmt.Println("#-------------------------------------------------------------")
}

func NewAxis(start, end float64, n uint32) *Grid1D {
	length := end - start
	dr := length / float64(n)
	dk := 2.0 * math.Pi / length
	kIn := -math.Pi / dr
	kFin := math.Pi / dr
	kLen := kFin - kIn
	cutoffE := math.Pow(kFin, 2) / 2

	return &Grid1D{
		nPoints: n,
		rMin:    start,
		rMax:    end,
		boxLen:  length,
		dr:      dr,
		dk:      dk,
		kMin:    kIn,
		kMax:    kFin,
		kLength: kLen,
		cutoffE: cutoffE,
	}
}

func (a *Grid1D) Redefine(start, end float64, n uint32) {
	a.nPoints = n
	a.rMin = start
	a.rMax = end
	a.boxLen = end - start
	a.dr = a.boxLen / float64(n)
	a.dk = 2.0 * math.Pi / a.boxLen
	a.kMin = -math.Pi / a.dr
	a.kMax = math.Pi / a.dr
	a.kLength = a.kMax - a.kMin
	a.cutoffE = math.Pow(a.kMax, 2) / 2
}

// SetupMomentum fills P with the standard discrete Fourier-space ordering
// (positive frequencies followed by negative ones). Requires SetupSpatial first.
func (a *Grid1D) SetupMomentum() {
	nby2 := a.nPoints / 2
	a.P = make([]float64, a.nPoints)
	a.P[0] = 0.
	a.P[nby2] = -float64(nby2) * a.dk
	for i := uint32(1); i < nby2; i++ {
		a.P[i] = -float64(i) * a.dk
		a.P[i+nby2] = float64(nby2-i) * a.dk
	}
}

func (a *Grid1D) GetKinE() []float64 {
	nby2 := a.nPoints / 2
	ke := make([]float64, a.nPoints)
	ke[0] = 0.
	ke[nby2] = math.Pow(-float64(nby2)*a.dk, 2)
	for i := uint32(1); i < nby2; i++ {
		ke[i] = math.Pow(-float64(i)*a.dk, 2)
		ke[i+nby2] = math.Pow(float64(nby2-i)*a.dk, 2)
	}
	return ke
}

type TimeGrid struct {
	NT   int
	T0   float64
	TEnd float64
	DT   float64
}

func NewTimeGrid(t0, dt float64, nt int) *TimeGrid {
	return &TimeGrid{
		NT:   nt,
		T0:   t0,
		DT:   dt,
		TEnd: t0 + float64(nt)*dt,
	}
}

func (grid *TimeGrid) Redefine(t0, dt float64, nt int) {
	grid.T0 = t0
	grid.TEnd = dt
	grid.DT = dt
	grid.NT = nt
}

// Grid is a 1D Grid1D with an associated softcore potential.
type Grid struct {
	*Grid1D
	DT      float64
	Nstates int
	Pot     []float64
}

func New(x0, xend float64, nx int) *Grid {
	return &Grid{
		Grid1D:  NewAxis(x0, xend, nx),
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
