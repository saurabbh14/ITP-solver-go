package grid

import (
	"math"
	"fmt"
	"os"

	"itp-solver-go/src/internal/config"
)

type Grid2D struct {

	Grid

	NR      int
	R0      float64
	REnd    float64
	DR      float64
	DPR     float64

	Vstates int

	R   []float64
	PR  []float64
	PotR []float64
  
    Pot [][]float64
}

func New2D(x0, xend, r0, rend float64, nx, nr int) *Grid2D {
	return &Grid2D{
		Grid: Grid{
			X0: 	x0,
			XEnd:	xend,
			Nx: 	nx,
			DT: 	0.005,
			X:		make([]float64, nx),
			Px: 	make([]float64, nx),
			Potx:   make([]float64, nx),
			Nstates: 1,
		},

		R0: 	r0,
		REnd:	rend,
		NR:		nr,	
		R:      make([]float64, nr),
		PR:     make([]float64, nr),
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

// ComputeTotalPotential builds the softcore potential for the given configuration.
func (g *Grid2D) ComputeTotalPotential(cfg config.Config) {
	g.Pot = make([][]float64, g.NR)
	for i := 0; i < g.NR; i++ {
		g.Pot[i] = make([]float64, g.Nx)
		g.ComputePotential(g.R[i], cfg.ZEff, cfg.Alpha2, cfg.Frame)
		for j := 0; j < g.Nx; j++ {
			g.Pot[i][j] = g.Potx[j]
		}
	}
}

// print potential values to a file
func (g *Grid2D) PrintPotential(cfg config.Config) {
	filename := fmt.Sprintf("potential2D_%v.dat", cfg.Frame)
	file, err := os.Create(filename)
	if err != nil {
		fmt.Println("Unable to create potential file")
	}
	defer file.Close()

	fmt.Fprintln(file, "# R(a.u)	x(a.u.)		Potential(a.u.)")
	for i, R := range g.R {
		for j, x := range g.X {
			fmt.Fprintf(file, "%f %f %f\n", R, x, g.Pot[i][j])
		}
		fmt.Fprintf(file, "\n")
	}
	fmt.Println("Potential is written to ", filename)
}