//go:build !purego

package main

import (
	"github.com/tuneinsight/lattigo/v6/ring"
	"math/bits"
)

// The ciphertext primes have up to 60 bits. A native IFMA lane has 52.
// Store w together with two radix-2^52 digits of w/m for a Shoup product.
// For x=x0+B*x1 < 8m and w/m=a/B+b/B²+rho, the quotient estimate
// x1*a + floor(x0*a/B) + floor(x1*b/B) never overshoots x*w/m.
// Its error is < 2+x0/B+(8m)/B² < 4. Hence the low 64 bits of
// x*w - estimate*m give the true residual in [0,4m).
func shoup(w, m uint64) [3]uint64 {
	a, r := bits.Div64(w>>12, w<<52, m)
	b, _ := bits.Div64(r>>12, r<<52, m)
	return [3]uint64{w, a, b}
}

// wide holds a scalar triple for each group with stride >= 8. For the
// final three strides a block of 16 coefficients stays in registers.
type nttRoots struct {
	wide, narrow poly
	scale        [3]uint64
}
type fastNTT struct{ fw, bw nttRoots }

func prepareNTT(t *negacyclic) *fastNTT {
	n := len(t.fw)
	if !hasIFMA || n < 256 {
		return nil
	}
	f := t.f
	prepare := func(weights poly, scale uint64) nttRoots {
		tab := nttRoots{wide: make(poly, 3*n/8), narrow: make(poly, 72*n/16), scale: shoup(scale, f.m)}
		entry := func(i int) [3]uint64 { return shoup(ring.IMForm(weights[i], f.m, f.mr), f.m) }
		for i := 1; i < n/8; i++ {
			h := entry(i)
			copy(tab.wide[3*i:], h[:])
		}
		for base := 0; base < n; base += 16 {
			for j, span := range []int{4, 2, 1} {
				for k := 0; k < 8; k += span {
					h := entry((n+base)/(2*span) + k/span)
					for r, w := range h {
						for i := 0; i < span; i++ {
							tab.narrow[72*(base/16)+24*j+8*r+k+i] = w
						}
					}
				}
			}
		}
		return tab
	}
	// Convert coefficient residues to Montgomery evaluations on forward
	// and absorb both inverse scaling factors into a single multiplication.
	return &fastNTT{prepare(t.fw, f.mont(1)), prepare(t.bw, f.mul(f.mul(t.invN, 1), 1))}
}

var shuffles = [6][8]uint64{
	{0, 1, 8, 9, 4, 5, 12, 13}, {2, 3, 10, 11, 6, 7, 14, 15},
	{0, 8, 1, 9, 2, 10, 3, 11}, {4, 12, 5, 13, 6, 14, 7, 15},
	{0, 2, 4, 6, 8, 10, 12, 14}, {1, 3, 5, 7, 9, 11, 13, 15},
}

//go:noescape
func forwardStage(x []uint64, roots poly, m uint64, span int)

//go:noescape
func inverseStage(x []uint64, roots poly, m uint64, span int)

//go:noescape
func forwardTail(x []uint64, roots poly, m uint64, perm *[6][8]uint64)

//go:noescape
func inverseHead(x []uint64, roots poly, m uint64, perm *[6][8]uint64)

//go:noescape
func canonical(x []uint64, scale *[3]uint64, m uint64)

func (s *fastNTT) forward(x []uint64, m uint64) {
	for d := len(x) / 2; d >= 8; d /= 2 {
		forwardStage(x, s.fw.wide[3*(len(x)/(2*d)):], m, d)
	}
	forwardTail(x, s.fw.narrow, m, &shuffles)
	canonical(x, &s.fw.scale, m)
}
func (s *fastNTT) inverse(x []uint64, m uint64) {
	inverseHead(x, s.bw.narrow, m, &shuffles)
	for d := 8; d < len(x); d *= 2 {
		inverseStage(x, s.bw.wide[3*(len(x)/(2*d)):], m, d)
	}
	canonical(x, &s.bw.scale, m)
}

func weightScale(v poly, m uint64) {
	check(len(v) > 0 && len(v)%8 == 0, "matrix weight length")
	u := shoup(1<<40, m)
	canonical(v, &u, m)
}
