package main

import "math/big"

// Unlike the fixed-key tensor scheme, each of these two instructions
// uses fresh tag keys in the order of the passes.
type edge struct {
	images []automorphism
	id     int
}
type linear struct{ baby, giant edge }
type bridge struct {
	gadget  []crtDigit
	u, v, w []cipher
	id      int
}
type level struct {
	maps  [4]linear
	input bridge
}
type schedule string

const (
	generic  schedule = "full"
	fused    schedule = "fused"
	terminal schedule = "terminal"
)

// A load followed immediately by a product can leave the intermediate
// in the split ring. A terminal computation is a distinct CRT control,
// since it never returns a bounded coefficient memory.
func (s schedule) reverseAfter(i int) bool {
	return s == generic || (s == fused && i == 1)
}

type denseProgram struct {
	mode               schedule
	h                  order
	t, p, q            *basis
	tq, pq, qp, qt, tp *baseChange
	ps, ts, radix      poly
	maps               [4]*matrix
	levels             []level
	// A residue branch defers its lift until the other branches finish.
	branch            bool
	auxiliary         *basis
	digits, digitBits int
	gadget            []crtDigit
	perLevel          bool
	direct            bool
	link              cipher
	pk                cipher
	publicPairs       int
	addr              []int
}

func makeDense(logN int, mode schedule) *denseProgram {
	h := ordering(logN)
	t, p, q := denseParams(h.n)
	a := &denseProgram{levels: make([]level, 2), digits: bridgeDigits, digitBits: bridgeBits, mode: mode, h: h, t: t, p: p, q: q, addr: make([]int, h.n)}
	for j := range a.addr {
		a.addr[j] = j
	}
	a.ps = q.scalars(p.M)
	a.ts = q.scalars(t.M)
	a.radix = q.scalars(new(big.Int).Lsh(big.NewInt(1), lastBits))
	a.tq = newChange(t, q)
	a.pq = newChange(p, q)
	a.qp = newChange(q, p)
	a.qt = newChange(q, t)
	a.tp = newChange(t, p)
	for i := range a.maps {
		if mode == terminal || i < 2 && mode == fused {
			continue
		}
		shape := makeShape(h, i == 0 || i == 3, i < 2)
		dst := p
		if i == 3 {
			dst = q
		}
		a.maps[i] = makeMatrix(h, shape, t, dst)
	}
	return a
}

func (a *denseProgram) setup(val *validator) [2]state {
	k := newKeyStream(a, false)
	k.observeSecret(val, k.secret)
	units := a.p.unit(val.keys[0][0], k.coins)
	for i := range a.levels {
		a.levels[i] = k.level(i != 0 && a.mode == generic, a.mode.reverseAfter(i), val)
	}
	return units
}

func (a *denseProgram) encrypt(x ints) cipher {
	t := fresh()
	q := a.q
	c := q.encryptZero(a.pk, t, t.binomial, a.ps)
	u := a.h.encode(a.tq, x)
	q.add(c.b, u)
	q.put(u)
	return c
}

func (a *denseProgram) prepare(k bridge, c cipher) input {
	if len(k.gadget) != 0 {
		return a.prepareCRT(k, c)
	}
	q := a.q
	u := split(q, q, c.a, false, a.digitBits, a.digits)
	v := split(q, q, c.b, false, a.digitBits, a.digits)
	z := input{cipher{q.copy(c.b), q.zero()}, cipher{q.zero(), q.zero()}}
	add := func(y cipher, f poly, d cipher) { q.acc(y.b, f, d.b); q.acc(y.a, f, d.a) }
	for j := 0; j < a.digits; j++ {
		add(z.value, u[j], k.u[j])
		add(z.tag, v[j], k.v[j])
		add(z.tag, u[j], k.w[j])
		q.put(u[j])
		q.put(v[j])
	}
	return z
}
