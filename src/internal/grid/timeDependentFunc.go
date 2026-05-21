package grid

import "math"

type TDPerturbation interface {
	EvaluateAtTime(t float64) float64
}

type Sinusoidal struct {
	v0    float64
	omega float64
	phi   float64
}

func NewSin(v0, omega, phi float64) *Sinusoidal {
	return &Sinusoidal{v0, omega, phi}
}

func (S *Sinusoidal) Redefine(v0, omega float64, phi float64) {
	S.v0 = v0
	S.omega = omega
	S.phi = phi
}

func (S *Sinusoidal) SetStrength(strength float64) { S.v0 = strength }
func (S *Sinusoidal) SetFrequency(omega float64)   { S.omega = omega }
func (S *Sinusoidal) SetPhase(phi float64)         { S.phi = phi }
func (S *Sinusoidal) EvaluateAtTime(value float64) float64 {

	return S.v0 * math.Sin(value*S.omega+S.phi)
}

type ProductTDPerturbation struct {
	funcs []TDPerturbation
}

func NewProductFunc(fs ...TDPerturbation) *ProductTDPerturbation {
	return &ProductTDPerturbation{funcs: fs}
}

func (PF *ProductTDPerturbation) Redefine(funcs ...TDPerturbation) {
	PF.funcs = funcs
}

func (PF *ProductTDPerturbation) Add(f TDPerturbation) {
	PF.funcs = append(PF.funcs, f)
}

func (PF *ProductTDPerturbation) EvaluateAtTime(t float64) float64 {
	s := 1.0
	for _, f := range PF.funcs {
		s *= f.EvaluateAtTime(t)
	}
	return s
}

type SumFunc struct {
	funcs []TDPerturbation
}

func NewSumFunc(fs ...TDPerturbation) *SumFunc {
	return &SumFunc{funcs: fs}
}

func (sf *SumFunc) Redefine(fs ...TDPerturbation) {
	sf.funcs = fs
}

func (sf *SumFunc) Add(f TDPerturbation) {
	sf.funcs = append(sf.funcs, f)
}

func (sf *SumFunc) EvaluateAtTime(t float64) float64 {
	var s float64
	for _, f := range sf.funcs {
		s += f.EvaluateAtTime(t)
	}
	return s
}

type Gaussian struct {
	v0    float64
	t0    float64
	sigma float64
}

func NewGaussian(v0, t0, sigma float64) *Gaussian {
	return &Gaussian{v0, t0, sigma}
}

func (G *Gaussian) Redefine(v0, t0, sigma float64) {
	G.v0, G.t0, G.sigma = v0, t0, sigma
}

func (G *Gaussian) SetStrength(v0 float64) { G.v0 = v0 }
func (G *Gaussian) SetCenter(t0 float64)   { G.t0 = t0 }
func (G *Gaussian) SetWidth(sigma float64) { G.sigma = sigma }

func (G *Gaussian) EvaluateAtTime(t float64) float64 {
	d := t - G.t0
	return G.v0 * math.Exp(-d*d/(2*G.sigma*G.sigma))
}

type TrapezoidalRamp struct {
	v0             float64
	t1, t2, t3, t4 float64
}

func NewTrapezoidalRamp(v0, t1, t2, t3, t4 float64) *TrapezoidalRamp {
	return &TrapezoidalRamp{v0, t1, t2, t3, t4}
}

func (TR *TrapezoidalRamp) Redefine(v0, t1, t2, t3, t4 float64) {
	TR.v0 = v0
	TR.t1, TR.t2, TR.t3, TR.t4 = t1, t2, t3, t4
}

func (TR *TrapezoidalRamp) SetStrength(v0 float64) { TR.v0 = v0 }

func (TR *TrapezoidalRamp) EvaluateAtTime(t float64) float64 {
	switch {
	case t < TR.t1 || t > TR.t4:
		return 0.0
	case t < TR.t2:
		return TR.v0 * (t - TR.t1) / (TR.t2 - TR.t1)
	case t < TR.t3:
		return TR.v0
	default:
		return TR.v0 * (TR.t4 - t) / (TR.t4 - TR.t3)
	}
}

type SinusoidalRamp struct {
	v0             float64
	t1, t2, t3, t4 float64
}

func NewSinusoidalRamp(v0, t1, t2, t3, t4 float64) *SinusoidalRamp {
	return &SinusoidalRamp{v0, t1, t2, t3, t4}
}

func (SR *SinusoidalRamp) Redefine(v0, t1, t2, t3, t4 float64) {
	SR.v0 = v0
	SR.t1, SR.t2, SR.t3, SR.t4 = t1, t2, t3, t4
}

func (SR *SinusoidalRamp) SetStrength(v0 float64) { SR.v0 = v0 }

func (SR *SinusoidalRamp) EvaluateAtTime(t float64) float64 {
	switch {
	case t < SR.t1 || t > SR.t4:
		return 0.0
	case t < SR.t2:
		phase := 0.5 * math.Pi * (t - SR.t1) / (SR.t2 - SR.t1)
		s := math.Sin(phase)
		return SR.v0 * s * s
	case t < SR.t3:
		return SR.v0
	default:
		phase := 0.5 * math.Pi * (SR.t4 - t) / (SR.t4 - SR.t3)
		s := math.Sin(phase)
		return SR.v0 * s * s
	}
}
