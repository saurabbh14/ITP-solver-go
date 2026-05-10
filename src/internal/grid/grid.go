package grid

import (
	"fmt"
	"math"
	"os"

	"itp-solver-go/src/internal/config"
)

type GridSetup interface {
	SetupSpatial()
	SetupMomentum()
	ComputePotential()
	PrintPotential()
}

type Grid struct {
	Nx      int
	X0      float64
	XEnd    float64
	DX      float64
	DPX     float64
	DT      float64
	Nstates int

	X   []float64
	Px  []float64
	Potx []float64
}

func New(x0, xend float64, nx int) *Grid {
	return &Grid{
		Nx:      nx,
		X0:      x0,
		XEnd:    xend,
		DT:      0.005,
		Nstates: 1,
		X:       make([]float64, nx),
		Px:      make([]float64, nx),
		Potx:     make([]float64, nx),
	}
}

// SetupSpatial initializes the coordinate grid and the spacing values.
func (g *Grid) SetupSpatial() {
	g.DX = (g.XEnd - g.X0) / float64(g.Nx-1)
	for i := 0; i < g.Nx; i++ {
		g.X[i] = g.X0 + float64(i)*g.DX
	}
	g.DPX = (2.0 * math.Pi) / (g.DX * float64(g.Nx))
}

// SetupMomentum fills the momentum grid using the standard discrete Fourier-space ordering.
func (g *Grid) SetupMomentum() {
	half := g.Nx / 2
	for i := 0; i < g.Nx; i++ {
		if i < half {
			g.Px[i] = float64(i) * g.DPX
		} else {
			g.Px[i] = -float64(g.Nx-i) * g.DPX
		}
	}
}

// ComputePotential builds the softcore potential for the given configuration.
func (g *Grid) ComputePotential(RFix, ZEff, Alpha2 float64, frame config.Frame) {
	halfR := RFix * 0.5
	switch frame {
	case config.FrameLab:
		for i := 0; i < g.Nx; i++ {
			dx1 := g.X[i] - halfR
			dx2 := g.X[i] + halfR
			v1 := -ZEff / math.Sqrt(dx1*dx1+Alpha2)
			v2 := -ZEff / math.Sqrt(dx2*dx2+Alpha2)
			g.Potx[i] = v1 + v2
		}
	case config.FrameKH: // time-independent KH with high-intensity high-frequency approximation.
		alpha0 := 2.5
		for i := 0; i < g.Nx; i++ {
			v1_t := 0.0
			v2_t := 0.0
			for t := 0; t < int(2*math.Pi/g.DT); t++ {
				time := float64(t) * g.DT  
				dx1 := g.X[i] - halfR + alpha0 * math.Cos(time)
				dx2 := g.X[i] + halfR + alpha0 * math.Cos(time)
				v1_t += 1.0/math.Sqrt(dx1*dx1+Alpha2)
				v2_t += 1.0/math.Sqrt(dx2*dx2+Alpha2)		
			}
			v1 := -ZEff * v1_t * g.DT / (2 * math.Pi)
			v2 := -ZEff * v2_t * g.DT / (2 * math.Pi)
			g.Potx[i] = v1 + v2
		}
	default:
		for i := 0; i < g.Nx; i++ {
			dx1 := g.X[i] - halfR
			dx2 := g.X[i] + halfR
			v1 := -ZEff / math.Sqrt(dx1*dx1+Alpha2)
			v2 := -ZEff / math.Sqrt(dx2*dx2+Alpha2)
			g.Potx[i] = v1 + v2
		}
	}
}

// print potential values to a file
func (g *Grid) PrintPotential(cfg config.Config, RFix float64) {
	filename := fmt.Sprintf("potential_%v_at_%.2f.dat", cfg.Frame, RFix)
	file, err := os.Create(filename)
	if err != nil {
		fmt.Println("Unable to create potential file")
	}
	defer file.Close()

	for i, x := range g.X {
		fmt.Fprintf(file, "%f %f\n", x, g.Potx[i])
	}
	fmt.Println("Potential is written to ", filename)
}