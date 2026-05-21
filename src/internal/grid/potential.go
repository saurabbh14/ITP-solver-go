package grid

import (
	"fmt"
	"math"
	"math/cmplx"
)

type VarType interface {
	float64 | complex128
}

type Function[T VarType] interface {
	EvaluateOneDimAt(x T) T
	EvaluateTimeOneDimAt(x T, t float64) T
}

// SoftCore with generic type parameter
type SoftCore[T VarType] struct {
	Charge    float64
	Centre    float64
	SoftParam float64
}

func (sc SoftCore[T]) EvaluateTimeOneDimAt(x T, t float64) T {
	//TODO implement me
	panic("implement me")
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

func (sc SoftCore[T]) EvaluateOnGridInPlace(fn, x []T) {
	for i, xi := range x {
		fn[i] = sc.EvaluateOneDimAt(xi)
	}
}

type H2plus[T VarType] struct {
	pot SoftCore[T]
	rad float64
}

func (h2p H2plus[T]) EvaluateTimeOneDimAt(x T, t float64) T {
	//TODO implement me
	panic("implement me")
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

func (h2p H2plus[T]) EvaluateOnGridInPlace(fn, x []T) {
	for i, xi := range x {
		fn[i] = h2p.EvaluateOneDimAt(xi)
	}
}
