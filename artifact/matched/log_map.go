package main

import "github.com/tuneinsight/lattigo/v6/ring"

// Signed scatter maps for the fixed-key logarithmic construction. Each
// source coefficient moves to X^position modulo X^N+1. A negative entry
// denotes deletion. Destinations may coincide after column doubling.
type scatter []int

func signedMap(n int, at func(int) int) scatter {
	a := make(scatter, n)
	for i := range a {
		j := at(i)
		if j >= 0 {
			j &= 2*n - 1
		}
		a[i] = j
	}
	return a
}

func (g scatter) apply(b *basis, x poly) poly {
	if x == nil {
		return nil
	} // compilation
	n := b.n
	check(len(g) == n && len(x) == b.size(), "signed map")
	out := b.zero()
	for k, m := range b.mod {
		u, v := b.limb(x, k), b.limb(out, k)
		for i, j := range g {
			if j < 0 {
				continue
			}
			if j >= n {
				v[j-n] = ring.CRed(v[j-n]+m-u[i], m)
			} else {
				v[j] = ring.CRed(v[j]+u[i], m)
			}
		}
	}
	return out
}

func (g scatter) secret(s ints) ints {
	z := make(ints, len(s))
	used := make([]bool, len(s))
	for i, j := range g {
		if j < 0 {
			continue
		}
		pos := j % len(s)
		check(!used[pos], "switch secret image must be a signed partial permutation")
		used[pos] = true
		z[pos] = s[i]
		if j >= len(s) {
			z[pos] = -z[pos]
		}
	}
	return z
}

func shiftMap(n, h int) scatter {
	return signedMap(n, func(i int) int { return (i + h) & (2*n - 1) })
}
func sigmaMap(n, g int) scatter {
	check(g&1 != 0, "odd automorphism")
	return signedMap(n, func(i int) int { return (g * i) & (2*n - 1) })
}
func rowSign(n, L int) scatter {
	return signedMap(n, func(i int) int { return i + n*((i/L)&1) })
}
func rowKey(n, L, start int) scatter {
	return signedMap(n, func(i int) int {
		col := i % L
		if col < start || col >= start+L/2 {
			return -1
		}
		return i - start + n*((i/L)&1)
	})
}
func evenOddKey(n, L, c int) scatter {
	return signedMap(n, func(i int) int {
		if i&1 != c {
			return -1
		}
		return i - i%L + (i%L)/2
	})
}
func doubleMap(n, L, c int) scatter {
	return signedMap(n, func(i int) int { return i + i%L + c })
}
