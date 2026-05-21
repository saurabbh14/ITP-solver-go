package grid

import (
	"math"

	"itp-solver-go/src/internal/config"
)

type Grid2D struct {
	Nx   int
	X0   float64
	XEnd float64
	DX   float64
	DPX  float64

	NR   int
	R0   float64
	REnd float64
	DR   float64
	DPR  float64

	Nstates int
	Vstates int

	X    []float64
	Px   []float64
	Potx []float64

	R    []float64
	PR   []float64
	PotR []float64

	Pot [][]float64
}

func New2D(x0, xend, r0, rend float64, nx, nr int) *Grid2D {
	return &Grid2D{
		X0:      x0,
		XEnd:    xend,
		R0:      r0,
		REnd:    rend,
		Nx:      nx,
		NR:      nr,
		Nstates: 1,
		X:       make([]float64, nx),
		Px:      make([]float64, nx),
		Potx:    make([]float64, nx),
		R:       make([]float64, nr),
		PR:      make([]float64, nr),
		PotR:    make([]float64, nr),
	}
}

// SetupSpatial initializes the coordinate grid and the spacing values.
func (g *Grid2D) SetupSpatial() {
	g.DX = (g.XEnd - g.X0) / float64(g.Nx-1)
	for i := 0; i < g.Nx; i++ {
		g.X[i] = g.X0 + float64(i)*g.DX
	}
	g.DPX = (2.0 * math.Pi) / (g.DX * float64(g.Nx))

	g.DR = (g.REnd - g.R0) / float64(g.NR-1)
	for i := 0; i < g.NR; i++ {
		g.R[i] = g.R0 + float64(i)*g.DR
	}
	g.DPR = (2.0 * math.Pi) / (g.DR * float64(g.NR))
}

// SetupMomentum fills the momentum grid using the standard discrete Fourier-space ordering.
func (g *Grid2D) SetupMomentum() {
	half := g.Nx / 2
	for i := 0; i < g.Nx; i++ {
		if i < half {
			g.Px[i] = float64(i) * g.DPX
		} else {
			g.Px[i] = -float64(g.Nx-i) * g.DPX
		}
	}

	halfR := g.NR / 2
	for i := 0; i < g.NR; i++ {
		if i < halfR {
			g.PR[i] = float64(i) * g.DPR
		} else {
			g.PR[i] = -float64(g.NR-i) * g.DPR
		}
	}
}

// ComputePotentialAt ComputePotential builds the softcore potential for the given configuration.
func (g *Grid2D) ComputePotentialAt(cfg config.Config, R float64) {
	halfR := R * 0.5
	switch cfg.Mode {
	case "Lab":
		for i := 0; i < g.Nx; i++ {
			dx1 := g.X[i] - halfR
			dx2 := g.X[i] + halfR
			v1 := -cfg.ZEff / math.Sqrt(dx1*dx1+cfg.Alpha2)
			v2 := -cfg.ZEff / math.Sqrt(dx2*dx2+cfg.Alpha2)
			g.Potx[i] = v1 + v2
		}
	case "KH": // time-independent KH with high-intensity high-frequency approximation.
		omega := 0.2
		alpha0 := 2.5
		dt := 0.005
		nt := int(2 * math.Pi / omega / dt)
		tg := NewTimeGridwithTimeStep(0.0, 0.005, nt)
		for i := 0; i < g.Nx; i++ {
			v1_t := 0.0
			v2_t := 0.0
			for _, time := range tg.Tgrid {
				dx1 := g.X[i] - halfR + alpha0*math.Cos(omega*time)
				dx2 := g.X[i] + halfR + alpha0*math.Cos(omega*time)
				v1_t += 1.0 / math.Sqrt(dx1*dx1+cfg.Alpha2)
				v2_t += 1.0 / math.Sqrt(dx2*dx2+cfg.Alpha2)
			}
			v1 := -cfg.ZEff * v1_t * tg.DT / (2 * math.Pi / omega)
			v2 := -cfg.ZEff * v2_t * tg.DT / (2 * math.Pi / omega)
			g.Potx[i] = v1 + v2
		}
	}
}
