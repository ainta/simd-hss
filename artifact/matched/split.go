package main

import (
	"github.com/tuneinsight/lattigo/v6/ring"
	"math/big"
	"math/bits"
)

// Matrix setup decomposes millions of centered 220-bit coefficients.
// With four limbs below 2^60 the *unreduced* CRT sum is below 4*2^240,
// and each CRT quotient fits in three words. This path applies to public
// constants. Longer and nonstandard decompositions use the big.Int path.
type fourWords [4]uint64
type smallCRT struct {
	m, half fourWords
	coeff   [4]fourWords
}

func words4(v *big.Int) (z fourWords) {
	check(v.Sign() >= 0 && v.BitLen() <= 256, "CRT constant")
	for i, w := range v.Bits() {
		z[i] = uint64(w)
	}
	return
}
func constants4(b *basis) (s smallCRT) {
	s.m, s.half = words4(b.M), words4(b.half)
	for j, q := range b.quot {
		s.coeff[j] = words4(q)
	}
	return
}
func sub4(a, b fourWords) (v fourWords, borrow uint64) {
	v[0], borrow = bits.Sub64(a[0], b[0], 0)
	v[1], borrow = bits.Sub64(a[1], b[1], borrow)
	v[2], borrow = bits.Sub64(a[2], b[2], borrow)
	v[3], borrow = bits.Sub64(a[3], b[3], borrow)
	return
}
func addMul4(z *fourWords, a fourWords, b uint64) {
	h0, l0 := bits.Mul64(a[0], b)
	h1, l1 := bits.Mul64(a[1], b)
	h2, l2 := bits.Mul64(a[2], b)
	var c uint64
	l1, c = bits.Add64(l1, h0, 0)
	l2, c = bits.Add64(l2, h1, c)
	h2 += c
	z[0], c = bits.Add64(z[0], l0, 0)
	z[1], c = bits.Add64(z[1], l1, c)
	z[2], c = bits.Add64(z[2], l2, c)
	z[3] += h2 + c
}
func (s *smallCRT) center(b *basis, x poly, i int) (fourWords, bool) {
	var z fourWords
	for j, f := range b.f {
		u := ring.MRed(x[i+j*b.n], b.inv[j], f.m, f.mr)
		addMul4(&z, s.coeff[j], u)
	}
	for {
		y, c := sub4(z, s.m)
		if c != 0 {
			break
		}
		z = y
	}
	if _, c := sub4(s.half, z); c != 0 {
		v, _ := sub4(s.m, z)
		return v, true
	}
	return z, false
}
func (v *fourWords) shift(w int) {
	if w >= 64 {
		*v = fourWords{v[1], v[2], v[3], 0}
		w -= 64
	}
	v[0] = v[0]>>w | v[1]<<(64-w)
	v[1] = v[1]>>w | v[2]<<(64-w)
	v[2] = v[2]>>w | v[3]<<(64-w)
	v[3] >>= w
}
func split4(src, dst *basis, x poly, w int, z []poly) {
	a := constants4(src)
	low := uint64(1)<<min(w, 64) - 1
	high := uint64(1)<<max(w-64, 0) - 1
	for j := 0; j < src.n; j++ {
		u, neg := a.center(src, x, j)
		for _, v := range z {
			l, h := u[0]&low, u[1]&high
			for k, m := range dst.mod {
				y := l
				if h != 0 || l >= m {
					top := h
					if top >= m {
						top %= m
					}
					_, y = bits.Div64(top, l, m)
				}
				if neg && y != 0 {
					y = m - y
				}
				v[k*src.n+j] = y
			}
			u.shift(w)
		}
	}
}
