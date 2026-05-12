package fft

/*
#cgo LDFLAGS: -lfftw3_threads -lfftw3 -lm
#include <fftw3.h>
*/
import "C"

import (
	"sync"
	"fmt"
	"math"
	"math/rand/v2"

	"github.com/jvlmdr/go-fftw/fftw"
)

func FFT(input []complex128) []complex128 {
	n := len(input)
	if n == 0 {
		return nil
	}
	if !isPowerOfTwo(n) {
		panic("FFT requires power-of-two length")
	}

	output := make([]complex128, n)
	for i := 0; i < n; i++ {
		output[i] = input[bitReverse(i, bitsNeeded(n))]
	}

	for length := 2; length <= n; length <<= 1 {
		angle := -2.0 * math.Pi / float64(length)
		wlen := complex(math.Cos(angle), math.Sin(angle))
		for i := 0; i < n; i += length {
			w := complex(1.0, 0.0)
			for j := 0; j < length/2; j++ {
				u := output[i+j]
				v := output[i+j+length/2] * w
				output[i+j] = u + v
				output[i+j+length/2] = u - v
				w *= wlen
			}
		}
	}

	return output
}

func IFFT(input []complex128) []complex128 {
	n := len(input)
	if n == 0 {
		return nil
	}
	if !isPowerOfTwo(n) {
		panic("IFFT requires power-of-two length")
	}

	output := make([]complex128, n)
	for i := 0; i < n; i++ {
		output[i] = input[bitReverse(i, bitsNeeded(n))]
	}

	for length := 2; length <= n; length <<= 1 {
		angle := 2.0 * math.Pi / float64(length)
		wlen := complex(math.Cos(angle), math.Sin(angle))
		for i := 0; i < n; i += length {
			w := complex(1.0, 0.0)
			for j := 0; j < length/2; j++ {
				u := output[i+j]
				v := output[i+j+length/2] * w
				output[i+j] = u + v
				output[i+j+length/2] = u - v
				w *= wlen
			}
		}
	}

	factor := 1.0 / float64(n)
	for i := range output {
		output[i] *= complex(factor, 0)
	}
	return output
}

/* FFTW for more efficient implementation */
type FFTW struct {
	buffer *fftw.Array
	planForward *fftw.Plan
	planBackward *fftw.Plan
	nPoints int
}

var fftwThreadsOnce sync.Once
func initFFTWThreads(threads int) {
    fftwThreadsOnce.Do(func() {
        C.fftw_init_threads()
        C.fftw_plan_with_nthreads(C.int(threads))
    })
}

func destroyFFTWThreads() {
	C.fftw_cleanup_threads()
	fmt.Println("FFTW Threads Cleaned!")
}

func NewFFTW(n, threads int) *FFTW {
	//initFFTWThreads(threads)
	buffer := fftw.NewArray(n)
	for i := 0; i < n; i++ {
		re := rand.NormFloat64()
		im := rand.NormFloat64()
		mag := math.Sqrt(re*re + im*im)
		buffer.Set(i, complex(re/mag, im/mag))
	}
	planForward := fftw.NewPlan(buffer, buffer, fftw.Forward, fftw.Estimate)
	planBackward := fftw.NewPlan(buffer, buffer, fftw.Backward, fftw.Estimate)
	return &FFTW{
		buffer: buffer,
		nPoints: n,
		planForward: planForward,
		planBackward: planBackward,
	}
}

func (f *FFTW) FFTWDestroyPlans() {
	if f.planForward != nil {
		f.planForward.Destroy()
	}
	if f.planBackward != nil {
		f.planBackward.Destroy()
	}
	fmt.Println("FFTW Plans destroyed!")
	//destroyFFTWThreads()
}

func (f *FFTW) Forward(input []complex128) []complex128 {
	n := len(input)
	if n == 0 {
		return nil
	}

	copy(f.buffer.Elems, input)
	f.planForward.Execute()
	copy(input, f.buffer.Elems)
	for i := range input {
		input[i] /= complex(math.Sqrt(float64(n)), 0)
	}
	return input
}
func (f *FFTW) Backward(input[]complex128) []complex128 {
	n := len(input)
	if n == 0 {
		return nil
	}

	copy(f.buffer.Elems, input)
	f.planBackward.Execute()
	copy(input, f.buffer.Elems)
	for i := range input {
		input[i] /= complex(math.Sqrt(float64(n)), 0)
	}
	return input
}

/* Helper functions */

func bitsNeeded(n int) int {
	bits := 0
	for 1<<bits < n {
		bits++
	}
	return bits
}

func bitReverse(value, bits int) int {
	reversed := 0
	for i := 0; i < bits; i++ {
		reversed = (reversed << 1) | (value & 1)
		value >>= 1
	}
	return reversed
}

func isPowerOfTwo(n int) bool {
	return n > 0 && n&(n-1) == 0
}
