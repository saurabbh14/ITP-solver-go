package solver

import (
	"fmt"
	"math"

	"itp-solver-go/src/internal/fft"
	"itp-solver-go/src/internal/grid"
)

const (
	maxSteps  = 1_000_000
	threshold = 1e-15
)

// RunImaginaryTime performs imaginary-time propagation for the first electronic state.
func RunImaginaryTime(g *grid.Grid, RFix float64) (float64, error) {
	Nx := g.Nx
	psi := make([]float64, Nx)
	psiPrev := make([]float64, Nx)
	initial := make([]float64, Nx)
	vpropx := make([]float64, Nx)

	f := fft.NewFFTW(Nx)
	defer f.FFTWDestroyPlans()

	xeq := RFix * 0.5
	for i := 0; i < Nx; i++ {
		initial[i] = math.Exp(-10.0*math.Pow(g.X[i]-xeq, 2)) + math.Exp(-10.0*math.Pow(g.X[i]+xeq, 2))
	}

	norm := integrateReal(initial, initial, g.DX)
	for i := range initial {
		initial[i] /= math.Sqrt(norm)
	}

	for i := 0; i < Nx; i++ {
		vpropx[i] = math.Exp(-0.5 * (g.DT / 10.0) * g.Pot[i])
	}

	copy(psi, initial)
	energy := 0.0
	kprop := make([]complex128, Nx)
	for i := 0; i < Nx; i++ {
		phase := -0.5 * (g.DT / 10.0) * g.Px[i] * g.Px[i]
		kprop[i] = complex(math.Exp(phase), 0)
	}

	for step := 0; step < maxSteps; step++ {
		copy(psiPrev, psi)
		previousEnergy := energy

		psiComplex := make([]complex128, Nx)
		for i := 0; i < Nx; i++ {
			psi[i] *= vpropx[i]
			psiComplex[i] = complex(psi[i], 0)
		}

		psiComplex = f.Forward(psiComplex)
		for i := 0; i < Nx; i++ {
			psiComplex[i] *= kprop[i]
		}
		psiComplex = f.Backward(psiComplex)

		for i := 0; i < Nx; i++ {
			psi[i] = real(psiComplex[i]) * vpropx[i]
		}

		energy = eigenvalueReal(psi, psiPrev, g.DT/10.0, g.DX)
		norm = integrateReal(psi, psi, g.DX)
		for i := 0; i < Nx; i++ {
			psi[i] /= math.Sqrt(norm)
		}

		if math.Abs(energy-previousEnergy) <= threshold {
			return energy, nil
		}

		if step == maxSteps-1 {
			return energy, fmt.Errorf("iteration not converged after %d steps", maxSteps)
		}
	}

	return energy, nil
}

func eigenvalueReal(A, B []float64, dt2 float64, dx float64) float64 {
	e1 := integrateReal(B, B, dx)
	e2 := integrateReal(A, A, dx)
	return (-0.5 / dt2) * math.Log(e2/e1)
}

func integrateReal(a, b []float64, dx float64) float64 {
	n := len(a)
	if n < 2 {
		return 0.0
	}
	sum := 0.5 * (a[0]*b[0] + a[n-1]*b[n-1])
	for i := 1; i < n-1; i++ {
		sum += a[i] * b[i]
	}
	return sum * dx
}
