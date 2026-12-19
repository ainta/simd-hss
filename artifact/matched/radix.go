package main

import (
	"github.com/tuneinsight/lattigo/v6/ring"
	"math/bits"
)

// Tensor uses 54-bit primes just below 2^54. For these we can accumulate
// the approximate quotients of a whole row, then reduce just once. With
// B=2^52, u=floor(B w/m) and 0<=x<m, floor(xu/B) is at most four
// below floor(xw/m). Each residual is in [0,5m), hence a row is below
// 35m. Subtracting m * floor(row / 2^54) leaves at most one correction
// for 2^54 - 2^45 < m < 2^54.
func radixWeights(w poly, f field) poly {
	v := make(poly, len(w)*2)
	for i, y := range w {
		x := ring.IMForm(y, f.m, f.mr)
		v[2*i] = x
		v[2*i+1], _ = bits.Div64(x>>12, x<<52, f.m)
	}
	return v
}

func (s radixStep) run(x []uint64, ordinary, wide poly, f field) {
	if wide == nil {
		s.apply(x, ordinary, f)
		return
	}
	d, w := s.step*s.left, s.width
	check(w >= 2 && w <= 7 && len(x)%(d*w) == 0 && len(wide) == 2*w*w*s.left, "mixed radix layout")
	for start := 0; start < len(x); start += w * d {
		for k := 0; k < s.left; k++ {
			radixBatch(&x[start+k*s.step], &wide[k*2*w*w], s.step, d, w, f.m)
		}
	}
}

func (t *mixed) firstAxis(x poly, inverse bool) {
	rows := len(x) / t.columns
	check(len(x) == len(t.scratch) && rows*t.columns == len(x), "transposed CRT fibers")
	y, f := t.scratch, t.f
	for j := 0; j < t.columns; j++ {
		dst := y[j*rows : (j+1)*rows]
		if inverse {
			for i := range dst {
				dst[i] = x[i*t.columns+j]
			}
		} else {
			for i := range dst {
				dst[i] = f.mont(x[i*t.columns+j])
			}
		}
	}
	if inverse {
		for i := t.head - 1; i >= 0; i-- {
			s := t.steps[i]
			s.run(y, s.bw, s.bwVec, f)
		}
	} else {
		for _, s := range t.steps[:t.head] {
			s.run(y, s.fw, s.fwVec, f)
		}
	}
	for j := 0; j < t.columns; j++ {
		src := y[j*rows : (j+1)*rows]
		if inverse {
			for i, v := range src {
				x[i*t.columns+j] = ring.IMForm(v, f.m, f.mr)
			}
		} else {
			for i, v := range src {
				x[i*t.columns+j] = v
			}
		}
	}
}
