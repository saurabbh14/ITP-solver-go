package grid

import (
	"fmt"
	"math"
	"math/cmplx"

	"gonum.org/v1/gonum/integrate/quad"
)

type VarType interface {
	float64 | complex128
}

type Function[T VarType] interface {
	EvaluateOneDimAt(x T) T
}

type TimeDependentFunction[T VarType] interface {
	Function[T]
	EvaluateTimeOneDimAt(x T, t float64, perturb TDPerturbation) T
}

type KHFunction interface {
	Function[float64]
	EvaluateKH(x float64) float64
}

// SoftCore with generic type parameter
type SoftCore[T VarType] struct {
	Charge    float64
	Centre    float64
	SoftParam float64
}

func NewSoftCore[T VarType](charge, center, softParam float64) *SoftCore[T] {
	return &SoftCore[T]{
		Charge:    charge,
		Centre:    center,
		SoftParam: softParam,
	}
}

func (sc SoftCore[T]) String() string {
	return fmt.Sprintf("Za/Sqrt((x - x0)^2 + a^2), where Za=%g, x0=%g, a^2=%g",
		sc.Charge, sc.Centre, sc.SoftParam*sc.SoftParam)
}

func (sc SoftCore[T]) setCenter(newCenter float64) {
	sc.Centre = newCenter
}

func (sc SoftCore[T]) setCharge(newCharge float64) {
	sc.Charge = newCharge
}

func (sc SoftCore[T]) setSoftParam(newSoftParam float64) {
	sc.SoftParam = newSoftParam
}

func (sc SoftCore[T]) EvaluateOneDimAt(x T) T {
	soft := sc.SoftParam * sc.SoftParam
	switch v := any(x).(type) {
	case float64:
		d := v - sc.Centre
		val := sc.Charge / math.Sqrt(d*d+soft)
		return any(val).(T)

	case complex128:
		d := v - complex(sc.Centre, 0.0)
		val := complex(sc.Charge, 0.0) / cmplx.Sqrt(d*d+complex(soft, 0.0))
		return any(val).(T)

	default:
		panic("unsupported type")
	}
}

func (sc SoftCore[T]) EvaluateTimeOneDimAt(x T, t float64, tdfunc TDPerturbation) T {
	shift := tdfunc.EvaluateAtTime(t)
	sc.setCenter(sc.Centre - shift)
	return sc.EvaluateOneDimAt(x)
}

func (sc SoftCore[T]) EvaluateKH(x, alpha0 float64, order uint8) float64 {
	tdfunc := NewSin(alpha0, 1, 0.)
	xT := any(x).(T)
	integrand := func(t float64) float64 {
		return any(sc.EvaluateTimeOneDimAt(xT, t, tdfunc)).(float64) * math.Cos(float64(order)*t)
	}
	result := quad.Fixed(integrand, 0., math.Pi, 64, quad.Legendre{}, 0)
	return result / (2 * math.Pi)
}

func (sc SoftCore[T]) EvaluateOnGridInPlace(fn, x []T) {
	for i, xi := range x {
		fn[i] = sc.EvaluateOneDimAt(xi)
	}
}

type H2plus[T VarType] struct {
	pot SoftCore[T]
	rad float64
}

func (h2p H2plus[T]) String() string {
	return fmt.Sprintf("Za=%g, Rad=%g, a=%g",
		h2p.pot.Charge, h2p.rad, h2p.pot.SoftParam)
}

func (h2p H2plus[T]) EvaluateOneDimAt(x T) T {
	switch any(x).(type) {
	case float64:
		h2p.pot.setCenter(-h2p.rad / 2)
		vzRad1 := h2p.pot.EvaluateOneDimAt(x)
		h2p.pot.setCenter(h2p.rad / 2)
		vzRad2 := h2p.pot.EvaluateOneDimAt(x)
		return vzRad1 + vzRad2

	case complex128:
		h2p.pot.setCenter(-h2p.rad / 2)
		vzRad1 := h2p.pot.EvaluateOneDimAt(x)
		h2p.pot.setCenter(h2p.rad / 2)
		vzRad2 := h2p.pot.EvaluateOneDimAt(x)
		return vzRad1 + vzRad2

	default:
		panic("unsupported type")
	}
}

func (h2p H2plus[T]) EvaluateTimeOneDimAt(x T, t float64, tdfunc TDPerturbation) T {
	shift := tdfunc.EvaluateAtTime(t)
	switch any(x).(type) {
	case float64:
		h2p.pot.setCenter(-h2p.rad/2 - shift)
		vzRad1 := h2p.pot.EvaluateOneDimAt(x)
		h2p.pot.setCenter(h2p.rad/2 - shift)
		vzRad2 := h2p.pot.EvaluateOneDimAt(x)
		return vzRad1 + vzRad2

	case complex128:
		h2p.pot.setCenter(-h2p.rad/2 - shift)
		vzRad1 := h2p.pot.EvaluateOneDimAt(x)
		h2p.pot.setCenter(h2p.rad/2 - shift)
		vzRad2 := h2p.pot.EvaluateOneDimAt(x)
		return vzRad1 + vzRad2

	default:
		panic("unsupported type")
	}
}

func (h2p H2plus[T]) EvaluateKH(x, alpha0 float64, order uint8) float64 {
	tdfunc := NewSin(alpha0, 1, 0.)
	xT := any(x).(T)
	integrand := func(t float64) float64 {
		return any(h2p.EvaluateTimeOneDimAt(xT, t, tdfunc)).(float64) * math.Cos(float64(order)*t)
	}
	result := quad.Fixed(integrand, 0., math.Pi, 64, quad.Legendre{}, 0)
	return result / (2 * math.Pi)
}

func (h2p H2plus[T]) EvaluateOnGridInPlace(fn, x []T) {
	for i, xi := range x {
		fn[i] = h2p.EvaluateOneDimAt(xi)
	}
}
