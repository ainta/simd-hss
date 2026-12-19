package main

import (
	"crypto/sha256"
	"encoding/binary"
	"fmt"
	"math/big"
	"slices"
	"testing"
)

func exact(t *testing.T, a, b poly) {
	t.Helper()
	if !slices.Equal(a, b) {
		if len(a) != len(b) {
			t.Fatalf("lengths %d and %d", len(a), len(b))
		}
		for j := range a {
			if a[j] != b[j] {
				t.Fatalf("word %d want %d got %d", j, b[j], a[j])
			}
		}
	}
}

func vector(b *basis, x ints) poly {
	a := make(poly, b.size())
	for k, f := range b.f {
		for j, v := range x {
			a[k*b.n+j] = f.signed(v)
		}
	}
	return a
}

func TestFFT(t *testing.T) {
	tape := stream(seed{1, 7})
	axes := kimAxes()
	n, m := space(axes)
	for _, b := range []*basis{
		newBasis(256, primes(60, 3, 512), neg(256)),
		newBasis(n, primes(54, 2, 2*m), tensor(axes)),
	} {
		x := tape.small(b.n, 3)
		u := b.embed(x)
		z := b.copy(u)
		b.inverse(z)
		exact(t, z, vector(b, x))
		z = b.uniform(tape)
		v := b.copy(z)
		b.forward(v)
		b.inverse(v)
		exact(t, v, z)
		one := make(ints, b.n)
		one[0] = 1
		exact(t, b.embed(one), b.scalar(big.NewInt(1)))
		if b.n == n {
			for _, a := range axes {
				mon := make(ints, n)
				mon[a.stride] = 1
				w := b.embed(mon)
				for j := 1; j <= a.m; j++ {
					want := make(ints, n)
					addPower(want, a, j, 1)
					exact(t, w, b.embed(want))
					if j < a.m {
						w = b.mul(w, b.embed(mon))
					}
				}
			}
			g := []int{56, 17, 47}
			idx := permutation(axes, g)
			for j, a := range axes {
				mon := make(ints, n)
				mon[a.stride] = 1
				y := b.permute(b.embed(mon), idx)
				want := make(ints, n)
				addPower(want, a, g[j], 1)
				exact(t, y, b.embed(want))
			}
		} else {
			mon := make(ints, b.n)
			mon[1] = 1
			y := b.embed(mon)
			for k, f := range b.f {
				for j, v := range b.limb(y, k) {
					exp := uint64(2*reversed(j, b.n) + 1)
					root := b.ft[k].(*negacyclic).root
					if v != f.mont(pow(root, exp, f.m)) {
						t.Fatal("Lattigo root order")
					}
				}
			}
			prod := b.mul(u, b.embed(mon))
			b.inverse(prod)
			want := append(ints{-x[b.n-1]}, x[:b.n-1]...)
			exact(t, prod, vector(b, want))
		}
	}
}

func TestCRT(t *testing.T) {
	tape := stream(seed{2})
	n := 256
	for _, l := range []int{4, 5, 15, 29, 32} {
		P := primes(60, l, 2*n)
		D := primes(54, 5, 2*n)
		p, d := newBasis(n, P, nil), newBasis(n, D, nil)
		for _, c := range []*baseChange{newChange(p, d), newChange(d, p), newChange(p, p)} {
			b, a := c.from, c.to
			x := b.uniform(tape)
			for i, m := range b.mod {
				v := b.limb(x, i)
				v[0], v[1] = modU(b.half, m), (modU(b.half, m)+1)%m
				v[2], v[3] = 0, m-1
			}
			z := c.coeffs(x)
			var tmp composer
			for j := 0; j < n; j++ {
				want := b.compose(x, j, true, &tmp)
				for k, m := range a.mod {
					if modU(want, m) != z[k*n+j] {
						t.Fatalf("bad CRT %d %d", j, k)
					}
				}
			}
		}
	}
}

func TestRound(t *testing.T) {
	n := 128
	P := primes(54, 10, 2*n)
	q := newBasis(n, P, neg(n))
	p, d := newBasis(n, P[:5], nil), newBasis(n, P[5:], nil)
	r := newRound(q, p, d)
	x := q.uniform(stream(seed{3}))
	y := q.copy(x)
	q.forward(y)
	r.inPlace(y)
	q.inverse(y)
	var tmp composer
	for j := 0; j < n; j++ {
		v := q.compose(x, j, false, &tmp)
		v.Add(v, d.half)
		v.Quo(v, d.M)
		v.Mod(v, p.M)
		if v.Cmp(p.half) > 0 {
			v.Sub(v, p.M)
		}
		for k, m := range q.mod {
			if y[k*n+j] != modU(v, m) {
				t.Fatal("distributed rounding")
			}
		}
	}
}

func TestProjectors(t *testing.T) {
	axes := kimAxes()
	expected := []int{54, 19, 42}
	for k, a := range axes {
		z := makeProjector(a, nil)
		if z.count != expected[k] {
			t.Errorf("factor %d has %d terms", a.m, z.count)
		}
		z.checkBasis()
		t.Logf("m=%d tested %d basis elements, %d coefficients, %d rotations", a.m, a.n, z.count, len(z.blocks)+a.baby-2)
	}
	check(len(address(axes, false)) == 495, "Kim slots")
}

// The table digest comes from the separate Decimal calculation in certify.py.
func TestGaussian(t *testing.T) {
	h := sha256.New()
	for _, z := range cdf {
		if err := binary.Write(h, binary.BigEndian, z); err != nil {
			t.Fatal(err)
		}
	}
	if fmt.Sprintf("%x", h.Sum(nil)) != "309cb10f79d4ca9865f697b04db461c950850fb579a00b0e62aa01c79477cd6a" {
		t.Fatal("integer CDF mismatch")
	}
}

func TestSchedule(t *testing.T) {
	h := ordering(16)
	for i, n := range [][2]int{{26, 10}, {15, 34}, {43, 12}, {8, 32}} {
		shape := makeShape(h, i == 0 || i == 3, i < 2)
		if len(shape.baby) != n[0] || len(shape.giant) != n[1] {
			t.Fatal("split schedule")
		}
	}
}

func BenchmarkC2(b *testing.B) {
	axes := kimAxes()
	n, m := space(axes)
	q := newBasis(n, primes(54, 10, 2*m), tensor(axes))
	x := q.uniform(stream(seed{123}))
	b.ResetTimer()
	for j := 0; j < b.N; j++ {
		q.forward(x)
		q.inverse(x)
	}
}

func BenchmarkNeg(b *testing.B) {
	_, _, q := denseParams(65536)
	x := q.uniform(stream(seed{123}))
	b.ResetTimer()
	for j := 0; j < b.N; j++ {
		q.forward(x)
		q.inverse(x)
	}
}

func TestConnectorAndRadix(t *testing.T) {
	// Compare the binary and ternary ring restriction against their
	// defining polynomials in the complete dimension of Construction 1.
	a := makeTrace()
	q := a.q
	src := stream(seed{19})
	inputs := src.small(162, 3)
	for kind, axis := range a.axes {
		z := a.connector(kind, inputs)
		u := q.embed(z)
		q.inverse(u)
		exact(t, u, vector(q, z))
		idx := []int{1, 1}
		idx[kind] = axis.g
		x, y := make(ints, q.n), make(ints, q.n)
		x[axis.stride] = 1
		addPower(y, axis, axis.g, 1)
		exact(t, q.permute(q.embed(x), permutation(a.axes, idx)), q.embed(y))
	}
	aux, _, bigQ := denseParams(256)
	for _, s := range []struct {
		b            *basis
		width, count int
		signed       bool
	}{{aux, firstBits, r, true}, {aux, lastBits, m, true}, {bigQ, bridgeBits, bridgeDigits, false}} {
		x := s.b.uniform(src)
		// Force both sides of the centering boundary as well as 0 and -1.
		for k, p := range s.b.mod {
			a := s.b.limb(x, k)
			a[0], a[1], a[2], a[3] = 0, p-1, modU(s.b.half, p), modU(new(big.Int).Add(s.b.half, big.NewInt(1)), p)
		}
		s.b.forward(x)
		parts := split(s.b, bigQ, x, s.signed, s.width, s.count)
		y := bigQ.zero()
		for j, z := range parts {
			w := new(big.Int).Lsh(big.NewInt(1), uint(s.width*j))
			bigQ.scale(z, bigQ.scalars(w))
			bigQ.add(y, z)
		}
		exact(t, y, newChange(s.b, bigQ).lift(x, nil))
	}
}

// If the auxiliary limbs were lifted before recombination each
// contributes its own wrap probability. Force a mismatch at every
// single limb and check that the joint centered lift still works.
func TestResidueLift(t *testing.T) {
	const n = 256
	primesT := primes(31, 7, 65536)
	aux := newBasis(n, primesT, neg(n))
	p := newBasis(n, primes(60, 7, 65536), neg(n))
	ch := newChange(aux, p)
	x := make(ints, n)
	for j := range x {
		x[j] = int64(j%53) - 26
	}
	x[0] = 27
	a := aux.zero()
	for i, m := range primesT {
		// Taking m/2 on every limb would put the joint value at
		// (T-1)/2 as well. Distinct offsets leave the joint value
		// away from its cut while every individual lift crosses it.
		a[n*i] = m/2 - uint64(i)
		for k := 1; k < n; k++ {
			a[n*i+k] = uint64(i*k*k) % m
		}
	}
	var scratch composer
	u0 := aux.compose(a, 0, true, &scratch)
	check(new(big.Int).Add(u0, big.NewInt(x[0])).Cmp(aux.half) <= 0, "joint cut")
	aux.forward(a)
	b := aux.copy(a)
	aux.add(b, aux.embed(x))
	u, v := ch.lift(a, nil), ch.lift(b, nil)
	p.sub(v, u)
	exact(t, v, p.embed(x))
}

func TestDenseVariants(t *testing.T) {
	denseRun(8, fused)
	denseRun(8, terminal)
	residueRun(8, "residue128")
	residueRun(8, "residue180")
}
