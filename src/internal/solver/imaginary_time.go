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
func RunImaginaryTime(g *grid.Grid, RFix float64, pot []float64, f *fft.FFTW) (float64, error) {
	Nx := g.Nx
	dt := g.DT
	psi := make([]float64, Nx)
	psiPrev := make([]float64, Nx)
	initial := make([]float64, Nx)

	xeq := RFix * 0.5
	for i := 0; i < Nx; i++ {
		initial[i] = math.Exp(-10.0*math.Pow(g.X[i]-xeq, 2)) + math.Exp(-10.0*math.Pow(g.X[i]+xeq, 2))
	}

	norm := integrateReal(initial, initial, g.DX)
	for i := range initial {
		initial[i] /= math.Sqrt(norm)
	}

	copy(psi, initial)
	energy := 0.0

	for step := 0; step < maxSteps; step++ {
		copy(psiPrev, psi)
		previousEnergy := energy

		//psi = splitOperatorStep(psi, pot, g, f, dt)
		psi = rk4ImaginaryStep(psi, pot, g, f, dt)


		energy = eigenvalueReal(psi, psiPrev, dt, g.DX)
		norm = integrateReal(psi, psi, g.DX)
		for i := 0; i < Nx; i++ {
			psi[i] /= math.Sqrt(norm)
		}

		if math.Abs(energy-previousEnergy) <= threshold {
			return energy, nil
		}

		if step == maxSteps-1 {
			return energy, fmt.Errorf("At R = %.3f, iteration not converged after %d steps", RFix, maxSteps)
		}
	}

	return energy, nil
}

func splitOperatorStep(psi, pot []float64, g *grid.Grid, f *fft.FFTW, dt float64) []float64 {
	Nx := g.Nx
	psiComplex := make([]complex128, Nx)
	for i := 0; i < Nx; i++ {
		psi[i] *= math.Exp(-0.5 * dt * pot[i])
		psiComplex[i] = complex(psi[i], 0)
	}
	psiComplex = f.Forward(psiComplex)
	for i := 0; i < Nx; i++ {
		psiComplex[i] *= complex(math.Exp(-0.5 * dt * g.Px[i] * g.Px[i]),0)
	}
	psiComplex = f.Backward(psiComplex)
	for i := 0; i < Nx; i++ {
		psi[i] = real(psiComplex[i]) * math.Exp(-0.5 * dt * pot[i])
	}
	return psi
}

// rk4ImaginaryStep performs one imaginary-time propagation step for psi using RK4.
// Replace the split-step propagation block in RunImaginaryTime with:
//
//	psi = rk4ImaginaryStep(psi, pot, g, f, dt)
func rk4ImaginaryStep(psi, pot []float64, g *grid.Grid, f *fft.FFTW, dt float64) []float64 {
	Nx := len(psi)
	k1 := make([]float64, Nx)
	k2 := make([]float64, Nx)
	k3 := make([]float64, Nx)
	k4 := make([]float64, Nx)
	tmp := make([]float64, Nx)
	result := make([]float64, Nx)

	Hpsi := hamiltonianReal(psi, pot, g, f)
	for i := 0; i < Nx; i++ {
		k1[i] = -Hpsi[i]
	}

	for i := 0; i < Nx; i++ {
		tmp[i] = psi[i] + 0.5*dt*k1[i]
	}
	Htmp := hamiltonianReal(tmp, pot, g, f)
	for i := 0; i < Nx; i++ {
		k2[i] = -Htmp[i]
	}

	for i := 0; i < Nx; i++ {
		tmp[i] = psi[i] + 0.5*dt*k2[i]
	}
	Htmp = hamiltonianReal(tmp, pot, g, f)
	for i := 0; i < Nx; i++ {
		k3[i] = -Htmp[i]
	}

	for i := 0; i < Nx; i++ {
		tmp[i] = psi[i] + dt*k3[i]
	}
	Htmp = hamiltonianReal(tmp, pot, g, f)
	for i := 0; i < Nx; i++ {
		k4[i] = -Htmp[i]
	}

	for i := 0; i < Nx; i++ {
		result[i] = psi[i] + dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6.0
	}
	return result
}

func hamiltonianReal(psi, pot []float64, g *grid.Grid, f *fft.FFTW) []float64 {
	Nx := len(psi)
	psiComplex := make([]complex128, Nx)
	for i := 0; i < Nx; i++ {
		psiComplex[i] = complex(psi[i], 0)
	}
	psiComplex = f.Forward(psiComplex)
	for i := 0; i < Nx; i++ {
		psiComplex[i] *= complex(0.5*g.Px[i]*g.Px[i], 0)
	}
	psiComplex = f.Backward(psiComplex)

	h := make([]float64, Nx)
	for i := 0; i < Nx; i++ {
		h[i] = real(psiComplex[i]) + pot[i]*psi[i]
	}
	return h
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
