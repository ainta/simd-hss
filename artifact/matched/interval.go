// KLLL (2026/485), Constructions 3, 5, 7 and 8. We use the BKS sign
// convention b = -as + e throughout. Each scalar has its own ciphertext.
// This makes the server-side cost of Eq. (6) visible in preparation.
package main

import (
	"fmt"
	"math/big"
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

type intervalProgram struct {
	*tensorProgram
	slots               int
	allowed             []int
	rotations           []automorphism
	ca                  cipher
	normalize, monomial poly
	unfold              []int
}

func makeInterval(binary bool) *intervalProgram {
	n, t := 65536, 128
	if binary {
		n, t = 8192, 32
	}
	var P, D []uint64
	if binary {
		P = primes(42, 2, 2*n)
		D = append(primes(45, 1, 2*n), primes(46, 1, 2*n)...)
	} else {
		z := primes(54, 10, 2*n)
		P, D = z[:5:5], z[5:]
	}
	q, p, d := newBasis(n, append(P, D...), neg(n)), newBasis(n, P, nil), newBasis(n, D, nil)
	v := &tensorProgram{q: q, p: p, d: d, gains: q.scalars(d.M), round: newRound(q, p, d), addr: make([]int, t)}
	for j := range v.addr {
		v.addr[j] = j
	}
	a := &intervalProgram{tensorProgram: v, slots: t, unfold: make([]int, n)}
	a.normalize = q.scalars(new(big.Int).ModInverse(big.NewInt(int64(t)), q.M))
	// It suffices that deg(s')+T(T-1)<N and deg(s)+T-1<N+1.
	// Retain N-T^2 eligible indices as in the concrete section.
	inv := int(new(big.Int).ModInverse(big.NewInt(int64(t)), big.NewInt(int64(n+1))).Int64())
	for j := range a.unfold {
		a.unfold[j] = j * inv % (n + 1)
		if j < n+1-t && j*t%(n+1) < n-t*(t-1) && len(a.allowed) < n-t*t {
			a.allowed = append(a.allowed, j)
		}
	}
	check(len(a.allowed) == n-t*t, "secret support")
	step := make(ints, n)
	step[t-1] = 1
	a.monomial = q.embed(step)
	return a
}

func (a *intervalProgram) sparse(t *tape) ints {
	z := make(ints, a.q.n)
	var w uint64
	for k, i := range a.allowed {
		if k%64 == 0 {
			w = t.word()
		}
		z[i] = int64(w & 1)
		w >>= 1
	}
	return z
}

func (a *intervalProgram) setup(v *validator) (unit [2]state) {
	q := a.q
	t := fresh()
	sk := a.sparse(t)
	sp := make(ints, q.n)
	for _, j := range a.allowed {
		sp[j*a.slots%(q.n+1)] = sk[j]
	}
	s := q.embed(sk)
	s1 := q.embed(sp)
	v.keys = [][]poly{{s}, {s1}}
	a.pk = q.key(s, nil, t, t.gaussian, nil)
	a.publicPairs = 1
	for step := 1; step < a.slots; step *= 2 {
		g := 1 + q.n/step
		idx := negPerm(q.n, g)
		back := negPerm(q.n, int(pow(uint64(g), uint64(q.n-1), uint64(2*q.n))))
		image := q.permute(s, back)
		q.scale(image, a.gains)
		a.rotations = append(a.rotations, automorphism{idx, q.key(s, image, t, t.gaussian, nil)})
		q.put(image)
		a.publicPairs++
	}
	y := q.copy(s1)
	q.scale(y, a.gains)
	a.ca = q.key(s, y, t, t.gaussian, nil)
	q.put(y)
	a.publicPairs++
	w := make(ints, q.n)
	for i := 0; i < a.slots; i++ {
		w[i] = 1
	}
	u := q.embed(w)
	unit[0] = state{q.uniform(t), q.uniform(t)}
	unit[1] = state{q.copy(unit[0].x), q.copy(unit[0].tag)}
	q.add(unit[1].x, u)
	q.acc(unit[1].tag, u, s)
	q.put(u)
	return
}

func (a *intervalProgram) encryptScalars(x ints) []input {
	q, t := a.q, fresh()
	zero := func() cipher {
		rho := q.embed(a.sparse(t))
		z := cipher{q.embed(t.gaussian(q.n)), q.embed(t.gaussian(q.n))}
		q.acc(z.b, rho, a.pk.b)
		q.acc(z.a, rho, a.pk.a)
		q.put(rho)
		return z
	}
	out := make([]input, len(x))
	for j, v := range x {
		z := input{zero(), zero()}
		gain := q.scalar(new(big.Int).Mul(big.NewInt(v), a.d.M))
		q.add(z.value.b, gain)
		q.add(z.tag.a, gain)
		q.put(gain)
		out[j] = z
	}
	return out
}

func (a *intervalProgram) pack(v []input) input {
	q := a.q
	n := len(v)
	cp := func(c cipher) cipher { return cipher{q.copy(c.b), q.copy(c.a)} }
	z := input{cp(v[n-1].value), cp(v[n-1].tag)}
	// Horner evaluation of sum_j X^((T-1)j) c_j.
	advance := func(dst, y poly) {
		q.acc(y, dst, a.monomial)
	}
	for j := n - 2; j >= 0; j-- {
		u := input{cp(v[j].value), cp(v[j].tag)}
		advance(z.value.a, u.value.a)
		advance(z.value.b, u.value.b)
		advance(z.tag.a, u.tag.a)
		advance(z.tag.b, u.tag.b)
		q.put(z.value.a)
		q.put(z.value.b)
		q.put(z.tag.a)
		q.put(z.tag.b)
		z = u
	}
	return z
}

// Embed in X^(N+1)-1, apply the inverse power map, reduce by X^N+1.
// A share may have a top term even when the shared message has none.
func (a *intervalProgram) convert(x poly) poly {
	q := a.q
	q.inverse(x)
	z := q.zero()
	for k, f := range q.f {
		src, dst := q.limb(x, k), q.limb(z, k)
		for j, u := range a.unfold {
			if u == q.n {
				dst[0] = ring.CRed(dst[0]+f.m-src[j], f.m)
			} else {
				dst[u] = ring.CRed(dst[u]+src[j], f.m)
			}
		}
	}
	q.forward(z)
	q.put(x)
	return z
}

func (a *intervalProgram) multiply(e *tensorEvaluator, x state, c []input) state {
	q := a.q
	t := cpu()
	packed := a.pack(c)
	e.prep = cpu() - t
	e.prepared = 2 * (a.slots - 1)
	v := e.base(x, packed)
	for _, ct := range []cipher{packed.value, packed.tag} {
		q.put(ct.a)
		q.put(ct.b)
	}
	for _, k := range a.rotations {
		y := e.rotate(v, k)
		q.plus(v, y)
		q.drop(y)
	}
	q.scale(v.x, a.normalize)
	q.scale(v.tag, a.normalize)
	e.scalar++
	// Type C -> A switches to the substituted secret before unpacking.
	y := state{q.copy(v.x), e.decrypt(v, a.ca)}
	q.drop(v)
	e.refresh(y)
	e.aut++
	e.save(q, 1, y)
	z := state{a.convert(y.x), a.convert(y.tag)}
	e.refresh(z)
	e.save(q, 0, z)
	return z
}

func (a *intervalProgram) server(e *tensorEvaluator, i int, unit state, cx, cy []input) result {
	start := cpu()
	var y, z state
	var out result
	out.load = e.measure(func() { y = a.multiply(e, unit, cy) })
	e.saveValue(a.q, y)
	out.mult = e.measure(func() { z = a.multiply(e, y, cx) })
	e.saveValue(a.q, z)
	a.q.drop(y)
	now := cpu()
	out.output = a.q.output(z.x, i, a.addr, nil)
	out.release = cpu() - now
	a.q.drop(z)
	out.audit = e.audit
	out.total = cpu() - start
	check(out.mult.DD == bits.Len(uint(a.slots))+2 && out.mult.aut == out.mult.DD-2, "interval counts")
	return out
}

func intervalRun(binary bool) {
	start := cpu()
	a := makeInterval(binary)
	constants := cpu() - start
	var val validator
	start = cpu()
	units := a.setup(&val)
	keys := cpu() - start
	t := fresh()
	slots := a.slots
	x, y := t.small(slots, 3), t.small(slots, 3)
	z := make(ints, slots)
	scheme := "interval"
	if binary {
		scheme = "interval175"
		for i := range x {
			x[i] = int64(t.word() & 1)
			y[i] = int64(t.word() & 1)
		}
	}
	for i := range z {
		z[i] = x[i] * y[i]
	}
	start = cpu()
	cx, cy := a.encryptScalars(x), a.encryptScalars(y)
	enc := cpu() - start
	printHeader(scheme, a.q.n, slots, nil, a.p, a.q, constants, keys, enc, a.publicPairs, 2*slots)
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := 0; i < 2; i++ {
		e := tensorEvaluator{tensorProgram: a.tensorProgram, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, a.encode(y), a.encode(z))
		res[i] = a.server(&e, i, units[i], cx, cy)
		res[i].report(i)
		fmt.Printf("rounding server=%d extra_shifts=%d\n", i, e.exceptional)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, slots)
}
