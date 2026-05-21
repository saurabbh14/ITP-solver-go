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

func (a *Grid1D) GetFuncOnGrid(function Function[float64]) []float64 {
	Pot := make([]float64, a.nPoints)
	for iGrid := 0; iGrid < int(a.nPoints); iGrid++ {
		Pot[iGrid] = function.EvaluateOneDimAt(a.P[iGrid])
	}
	return Pot
}

func (g *Grid1D) PrintPotential(cfg config.Config) error {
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
