package main

import (
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// The power-of-two case uses a vector kernel or Lattigo's transform. The auxiliary
// rings with degrees N and C use compatible roots in every common limb.
type negacyclic struct {
	f          field
	root, invN uint64
	fw, bw     poly
	fast       *fastNTT
}

func reversed(i, n int) int {
	return int(bits.Reverse64(uint64(i)) >> (64 - bits.TrailingZeros(uint(n))))
}

func neg(n int) func(field) transform {
	return func(f field) transform {
		check(n >= 16 && n&(n-1) == 0 && (f.m-1)%uint64(2*n) == 0, "negacyclic degree")
		var root uint64
		for z := uint64(2); ; z++ {
			root = pow(z, (f.m-1)/uint64(2*n), f.m)
			if pow(root, uint64(n), f.m) == f.m-1 {
				break
			}
		}
		a, b := make(poly, n), make(poly, n)
		x, y := f.mont(root), f.mont(pow(root, f.m-2, f.m))
		u, v := f.mont(1), f.mont(1)
		for j := 0; j < n; j++ {
			i := reversed(j, n)
			a[i], b[i] = u, v
			u, v = f.mul(u, x), f.mul(v, y)
		}
		t := &negacyclic{f: f, root: root, invN: f.mont(pow(uint64(n), f.m-2, f.m)), fw: a, bw: b}
		t.fast = prepareNTT(t)
		return t
	}
}

func (t *negacyclic) forward(x []uint64) {
	check(len(x) == len(t.fw), "NTT size")
	if t.fast != nil {
		t.fast.forward(x, t.f.m)
		return
	}
	m := t.f.m
	ring.NTTStandard(x, x, len(x), m, t.f.mr, t.f.br, t.fw)
	for i, v := range x {
		x[i] = ring.MForm(v, m, t.f.br)
	}
}

func (t *negacyclic) inverse(x []uint64) {
	check(len(x) == len(t.bw), "inverse NTT size")
	if t.fast != nil {
		t.fast.inverse(x, t.f.m)
		return
	}
	f := t.f
	ring.INTTStandard(x, x, len(x), t.invN, f.m, f.mr, t.bw)
	for i, v := range x {
		x[i] = ring.IMForm(v, f.m, f.mr)
	}
}

// A factor Phi_{p^e} occupies (p-1)h entries, h=p^(e-1). In
// coefficient order the last slice of a length-ph transform is zero.
// In frequency order skip the non-primitive coordinates from the start.
// Thus the implementation stores exactly phi(m) active positions, with
// the same values on the primitive grid as a zero-padded m-point DFT.
type axis struct {
	p, m, h, n, g, baby, stride int
	support                     []int
	units, at                   []int // frequency index <-> unit mod m
}

func makeAxis(p, m, g, baby, step int, S []int) axis {
	h := m / p
	check(h > 0 && h*p == m, "conductor")
	a := axis{p: p, m: m, h: h, n: m - h, g: g, baby: baby, stride: step, support: S, at: make([]int, m)}
	for i := range a.at {
		a.at[i] = -1
	}
	for j := 0; j < a.n; j++ {
		// Low base-p digits of the frequency are stored in the high
		// digits of the array index. The first frequency digit skips 0.
		r, u, t := j/h+1, j%h, p
		for d := h; d > 1; d /= p {
			check(d%p == 0, "prime power")
			r += t * (u / (d / p))
			u %= d / p
			t *= p
		}
		check(a.at[r] < 0, "primitive ordering")
		a.at[r] = j
		a.units = append(a.units, r)
	}
	return a
}

func kimAxes() []axis {
	return []axis{
		makeAxis(3, 81, 56, 6, 1, []int{0, 2, 3, 7, 8, 10, 15, 19, 21, 24, 25}),
		makeAxis(5, 25, 17, 4, 54, []int{0, 5, 6, 8, 9}),
		makeAxis(7, 49, 47, 6, 54*20, []int{1, 3, 6, 7, 12, 14, 15, 19, 20}),
	}
}

func space(axes []axis) (degree, conductor int) {
	degree, conductor = 1, 1
	for _, a := range axes {
		check(degree == a.stride, "axis order")
		degree *= a.n
		conductor *= a.m
	}
	return
}

func (a axis) power(k int) int { return int(pow(uint64(a.g), uint64((k%a.n+a.n)%a.n), uint64(a.m))) }

func (a axis) mapRoot(i, g int) int {
	k := i / a.stride % a.n
	d := a.at[a.units[k]*g%a.m]
	check(d >= 0, "nonunit root")
	return i + (d-k)*a.stride
}

func permutation(axes []axis, g []int) []int {
	n, _ := space(axes)
	check(len(g) == len(axes), "automorphism tuple")
	idx := make([]int, n)
	for i := range idx {
		v := i
		for j, a := range axes {
			v = a.mapRoot(v, g[j])
		}
		idx[i] = v
	}
	return idx
}

type radixStep struct {
	width, step, left int
	fw, bw            poly
	fwVec, bwVec      poly
}
type mixed struct {
	binary  *negacyclic
	f       field
	steps   []radixStep
	head    int
	columns int
	scratch poly
}

// The first butterfly in each direction is rectangular before pruning.
// Its inverse subtracts the highest coefficient in the p-term fiber from
// every other one. This performs reduction by 1+X^h+...+X^((p-1)h).
func factorSteps(f field, a axis) []radixStep {
	check((f.m-1)%uint64(a.m) == 0, "splitting modulus")
	var root uint64
	for j := uint64(2); ; j++ {
		root = pow(j, (f.m-1)/uint64(a.m), f.m)
		if pow(root, uint64(a.h), f.m) != 1 {
			break
		}
	}
	var list []radixStep
	for M := a.m; M > 1; M /= a.p {
		offset := 0
		if M == a.m {
			offset = 1
		}
		w, left := a.p-offset, M/a.p
		s := radixStep{width: w, step: a.stride, left: left, fw: make(poly, left*w*w), bw: make(poly, left*w*w)}
		tab := make(poly, M)
		tab[0] = f.mont(1)
		for i := 1; i < M; i++ {
			tab[i] = f.mul(tab[i-1], f.mont(root))
		}
		pi := f.mont(pow(uint64(a.p), f.m-2, f.m))
		for k := 0; k < left; k++ {
			for j := 0; j < w; j++ {
				for r := 0; r < w; r++ {
					e := (j + offset) * (k + left*r) % M
					s.fw[(k*w+j)*w+r] = tab[e]
					v := tab[(M-e)%M]
					if offset == 1 {
						correction := (j + 1) * (k + left*(a.p-1)) % M
						v = ring.CRed(v+f.m-tab[(M-correction)%M], f.m)
					}
					s.bw[(k*w+r)*w+j] = f.mul(v, pi)
				}
			}
		}
		if hasIFMA && s.step >= 8 && f.m < 1<<54 && f.m > (1<<54)-(1<<45) {
			s.fwVec = radixWeights(s.fw, f)
			s.bwVec = radixWeights(s.bw, f)
		}
		list = append(list, s)
		root = pow(root, uint64(a.p), f.m)
	}
	return list
}

func tensor(axes []axis) func(field) transform {
	return func(f field) transform {
		z := &mixed{f: f}
		n, _ := space(axes)
		for _, a := range axes {
			if a.p == 2 {
				check(a.stride == 1, "binary tensor factor")
				z.binary = neg(a.n)(f).(*negacyclic)
				continue
			}
			if a.stride == 1 && hasIFMA && n/a.n >= 8 && f.m < 1<<54 && f.m > (1<<54)-(1<<45) {
				// The first C2 dimension consists of 840 independent
				// 54-point transforms. One transpose puts these in lanes.
				z.columns = a.n
				z.scratch = make(poly, n)
				a.stride = n / a.n
				z.steps = append(z.steps, factorSteps(f, a)...)
				z.head = len(z.steps)
			} else {
				z.steps = append(z.steps, factorSteps(f, a)...)
			}
		}
		return z
	}
}

// p <= 7 and q_i < 2^60, hence a complete butterfly dot product needs
// just one Montgomery reduction. All tensor blocks are contiguous fibers.
//go:generate python3 butterflies.py

func (t *mixed) forward(x []uint64) {
	if t.binary != nil {
		n := len(t.binary.fw)
		for i := 0; i < len(x); i += n {
			t.binary.forward(x[i : i+n])
		}
	} else if t.head > 0 {
		t.firstAxis(x, false)
	} else {
		for i, v := range x {
			x[i] = t.f.mont(v)
		}
	}
	for _, s := range t.steps[t.head:] {
		s.run(x, s.fw, s.fwVec, t.f)
	}
}

func (t *mixed) inverse(x []uint64) {
	for i := len(t.steps) - 1; i >= t.head; i-- {
		s := t.steps[i]
		s.run(x, s.bw, s.bwVec, t.f)
	}
	if t.binary != nil {
		n := len(t.binary.fw)
		for i := 0; i < len(x); i += n {
			t.binary.inverse(x[i : i+n])
		}
	} else if t.head > 0 {
		t.firstAxis(x, true)
	} else {
		for i, v := range x {
			x[i] = ring.IMForm(v, t.f.m, t.f.mr)
		}
	}
}
