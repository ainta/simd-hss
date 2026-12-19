package main

import (
	"fmt"
	"time"
)

// Each small ring uses the same tags and public keys. Only the input
// encodings, public weights and final auxiliary projection vary. The
// arithmetic in R_p and R_q is shared across these executions.
type residueProgram struct {
	common  *denseProgram
	parts   []*denseProgram
	offsets map[*basis]int
}

func makeResidues(logN int, name string) *residueProgram {
	const step = 2 << 15
	width, count, digits := 31, 7, 10
	if name == "residue128" {
		width, count, digits = 42, 4, 7
	}
	h := ordering(logN)
	n := h.n
	mod := primes(width, count, step)
	t := newBasis(n, mod, neg(n))
	p := newBasis(n, primes(60, 7, step), neg(n))
	q := newBasis(n, primes(57, 15, step), neg(n))
	common := &denseProgram{
		mode: generic, h: h, t: t, p: p, q: q,
		ps: q.scalars(p.M), ts: q.scalars(t.M),
		pq: newChange(p, q), qp: newChange(q, p), tp: newChange(t, p),
		auxiliary: t, levels: make([]level, 3),
		digits: digits, digitBits: (q.M.BitLen() + digits - 1) / digits, addr: make([]int, n),
	}
	for i := range common.addr {
		common.addr[i] = i
	}
	u := &residueProgram{common: common, offsets: map[*basis]int{t: 0}}
	for j, modulus := range mod {
		b := newBasis(n, []uint64{modulus}, neg(n))
		u.offsets[b] = j * n
		a := *common
		a.branch = true
		a.t = b
		a.tq = newChange(b, q)
		a.qt = newChange(q, b)
		for i := range a.maps {
			shape := makeShapeWidth(h, i == 0 || i == 3, i < 2, 1)
			dst := p
			if i == 3 {
				dst = q
			}
			a.maps[i] = makeMatrix(h, shape, b, dst)
		}
		u.parts = append(u.parts, &a)
	}
	common.maps = u.parts[0].maps
	return u
}

func (r *residueProgram) encrypt(x ints) []cipher {
	a := make([]cipher, len(r.parts))
	for i, s := range r.parts {
		s.pk = r.common.pk
		a[i] = s.encrypt(x) // independent public-key randomness
	}
	return a
}

// Do not lift an individual residue into memory. The difference of
// the value is short only in the product ring. The same holds for its
// tag, since every branch ends under the same next secret.
func (r *residueProgram) evaluate(e *denseEvaluator, in state, c []cipher, depth int) state {
	a := r.common
	crt := a.t.empty()
	for i, s := range r.parts {
		e.denseProgram = s
		z := e.instruction(in, c[i], depth)
		copy(a.t.limb(crt.x, i), z.x)
		copy(a.t.limb(crt.tag, i), z.tag)
		s.t.drop(z)
	}
	e.denseProgram = a
	id := a.levels[depth].maps[3].giant.id
	e.save(a.t, id, crt)
	out := state{a.tp.lift(crt.x, e.coins), a.tp.lift(crt.tag, e.coins)}
	a.t.drop(crt)
	e.reset++
	e.save(a.p, id, out)
	return out
}

type followUp struct {
	mult                  record
	release, audit, total time.Duration
	output                poly
}

func (r *residueProgram) run(e *denseEvaluator, i int, unit state, cx, cy []cipher) (result, followUp) {
	var y, z, w state
	var out result
	var next followUp
	a := r.common
	now := cpu()
	out.load = e.measure(func() { y = r.evaluate(e, unit, cy, 0) })
	e.saveValue(a.p, y)
	out.mult = e.measure(func() { z = r.evaluate(e, y, cx, 1) })
	e.saveValue(a.p, z)
	a.p.drop(y)
	start := cpu()
	out.output = a.p.output(z.x, i, a.addr, e.coins)
	out.release = cpu() - start
	out.total = cpu() - now
	out.audit = e.audit
	now = cpu()
	next.mult = e.measure(func() { w = r.evaluate(e, z, cx, 2) })
	e.saveValue(a.p, w)
	a.p.drop(z)
	start = cpu()
	next.output = a.p.output(w.x, i, a.addr, e.coins)
	next.release = cpu() - start
	a.p.drop(w)
	next.total = cpu() - now
	next.audit = e.audit - out.audit
	return out, next
}

func residueRun(logN int, name string) {
	start := cpu()
	r := makeResidues(logN, name)
	constants := cpu() - start
	a := r.common
	val := validator{offsets: r.offsets}
	start = cpu()
	units := a.setup(&val)
	keys := cpu() - start
	n := a.h.n
	src := fresh()
	x, y := src.small(n, 3), src.small(n, 3)
	z, w := make(ints, n), make(ints, n)
	for i := range x {
		z[i] = x[i] * y[i]
		w[i] = x[i] * z[i]
	}
	start = cpu()
	cx, cy := r.encrypt(x), r.encrypt(y)
	enc := cpu() - start
	printHeader(name, n, n, a.t, a.p, a.q, constants, keys, enc, a.publicPairs, len(r.parts))
	for i, M := range a.maps {
		fmt.Printf("matrix id=%d baby=%d giant=%d\n", i, len(M.baby), len(M.giant))
	}
	var res [2]result
	var second [2]result
	var audit vectorCheck
	key := randomKey()
	for i := 0; i < 2; i++ {
		e := denseEvaluator{denseProgram: a, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, y, z, w)
		out, next := r.run(&e, i, units[i], cx, cy)
		res[i] = out
		out.report(i)
		m := next.mult
		fmt.Printf("instruction server=%d id=2 %s prep_s=%.9f eval_s=%.9f\n", i, m.fields(), m.prep.Seconds(), m.run.Seconds())
		fmt.Printf("continuation id=%d total_s=%.9f release_s=%.9f audit_s=%.9f\n", i, next.total.Seconds(), next.release.Seconds(), next.audit.Seconds())
		second[i].output = next.output
	}
	val.verify(res[0], res[1], x, y)
	val.verify(second[0], second[1], x, z)
	check(audit.seen == 3, "three decoded coefficient memories")
	printCheck(&val, &audit, 2*n)
}
