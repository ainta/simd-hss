package main

import "fmt"

type denseEvaluator struct {
	*denseProgram
	measurements
	coins   *tape
	compact bool
}

func (e *denseEvaluator) lift(x state) state {
	e.inner += 2
	return state{e.change(e.pq, x.x), e.change(e.pq, x.tag)}
}

func (e *denseEvaluator) dec(a state, c cipher) poly {
	var v poly
	if e.compact {
		v = e.q.dot2(a, c)
	} else {
		v = e.q.dot(a, c)
	}
	out := e.consume(e.qp, v)
	e.DD++
	e.outer++
	return out
}

func (e *denseEvaluator) rotate(x, lifted state, k edge, j int) state {
	g := k.images[j]
	tag := e.dec(lifted, g.ct)
	z := state{e.p.permute(x.x, g.idx), e.p.permute(tag, g.idx)}
	e.p.put(tag)
	e.aut++
	e.save(e.p, k.id, z)
	return z
}

func (e *denseEvaluator) babies(x state, k edge) []state {
	h := e.lift(x)
	v := make([]state, len(k.images))
	for i := range v {
		v[i] = e.rotate(x, h, k, i)
	}
	e.q.drop(h)
	return v
}

func (e *denseEvaluator) giant(sum, z state, k edge, i int) {
	a := e.lift(z)
	y := e.rotate(z, a, k, i)
	e.q.drop(a)
	e.p.plus(sum, y)
	e.p.drop(y)
	e.p.drop(z)
}

// V and H^{-1} share one group of baby steps across all output digits.
func (e *denseEvaluator) expand(x state, M *matrix, k linear) []state {
	p := e.p
	b := e.babies(x, k.baby)
	out := make([]state, M.out)
	rows := e.rows(p, M, b)
	for d := range out {
		group := e.newGiants()
		for i := range M.rows {
			z := rows(d, i)
			e.accumulate(group, z, k.giant, i)
		}
		out[d] = e.finalize(group, k.giant.id)
	}
	for _, x := range b {
		p.drop(x)
	}
	return out
}

// During interpolation, radix powers are folded into H before lifting.
func (e *denseEvaluator) combine(ch []state, k linear) state {
	p, M := e.p, e.maps[1]
	var baby []state
	for _, v := range ch {
		baby = append(baby, e.babies(v, k.baby)...)
		p.drop(v)
	}
	group := e.newGiants()
	rows := e.rows(p, M, baby)
	for i := range M.rows {
		z := rows(0, i)
		e.accumulate(group, z, k.giant, i)
	}
	for _, x := range baby {
		p.drop(x)
	}
	return e.finalize(group, k.giant.id)
}

// During evaluation, accumulate the signed digits in R_q and use
// t-scaled keys for the last giant steps. Both coordinates go to R_t.
func (e *denseEvaluator) finish(ch []state, k linear) state {
	q, p, t, M := e.q, e.p, e.t, e.maps[3]
	baby := make([]state, len(M.baby))
	for d := len(ch) - 1; d >= 0; d-- {
		a := e.lift(ch[d])
		for i := range baby {
			z := e.rotate(ch[d], a, k.baby, i)
			u := e.takeState(e.pq, z)
			e.inner += 2
			if d < len(ch)-1 {
				q.scale(baby[i].x, e.radix)
				q.scale(baby[i].tag, e.radix)
				q.plus(u, baby[i])
				q.drop(baby[i])
				e.scalar++
			}
			baby[i] = u
		}
		q.drop(a)
		p.drop(ch[d])
	}
	var sum state
	if e.compact {
		sum = e.finishBlocks(baby, k.giant)
	} else {
		sum = t.empty()
		for j, row := range M.rows {
			z := q.empty()
			for _, w := range row {
				q.accWeight(z, baby[w.baby], w.weights[0])
				e.matrix++
			}
			g := k.giant.images[j]
			tag := q.dot(z, g.ct)
			a := e.qt.lift(z.x, e.coins)
			b := e.qt.lift(tag, e.coins)
			q.drop(z)
			q.put(tag)
			y := state{t.permute(a, g.idx), t.permute(b, g.idx)}
			t.put(a)
			t.put(b)
			e.DD++
			e.aut++
			e.outer += 2
			e.save(t, k.giant.id, y)
			t.plus(sum, y)
			t.drop(y)
		}
		for _, x := range baby {
			q.drop(x)
		}
		e.save(t, k.giant.id, sum)
	}
	if e.branch {
		return sum
	}
	y := e.takeState(e.tp, sum)
	e.reset++
	e.save(p, k.giant.id, y)
	return y
}

func (e *denseEvaluator) instruction(x state, c cipher, index int) state {
	return e.applyLevel(x, c, e.levels[index], index > 0 && e.mode == generic, e.mode.reverseAfter(index))
}

// Leave the state in a split basis inside a block. Each invocation still
// consumes a new bridge and target tag, including at interior positions.
func (e *denseEvaluator) applyLevel(x state, c cipher, l level, forward, reverse bool) state {
	return e.applySum(x, input{value: c}, l, forward, reverse, state{}, input{})
}

func (e *denseEvaluator) applySum(x state, c input, l level, forward, reverse bool, unit state, d input) state {
	p, q := e.p, e.q
	w := e.ready(l.input, c)
	var v input
	if d.value.a != nil {
		v = e.ready(l.input, d)
	}
	if forward {
		parts := e.expand(x, e.maps[0], l.maps[0])
		x = e.combine(parts, l.maps[1])
	}
	a := e.lift(x)
	// The caller owns its original memory. Only the result of combine
	// above is local to this instruction.
	if forward {
		p.drop(x)
	}
	var z state
	if d.value.a == nil {
		z = state{e.dec(a, w.value), e.dec(a, w.tag)}
	} else {
		u := e.lift(unit)
		z = state{e.sumDec(a, w.value, u, v.value), e.sumDec(a, w.tag, u, v.tag)}
		q.drop(u)
		e.discard(v)
	}
	q.drop(a)
	e.discard(w)
	e.save(p, l.input.id, z)
	if !reverse {
		return z
	}
	parts := e.expand(z, e.maps[2], l.maps[2])
	p.drop(z)
	return e.finish(parts, l.maps[3])
}

func (e *denseEvaluator) run(i int, u state, cx, cy cipher) result {
	t := cpu()
	var y, z state
	var out result
	out.load = e.measure(func() { y = e.instruction(u, cy, 0) })
	e.saveValue(e.p, y)
	out.mult = e.measure(func() { z = e.instruction(y, cx, 1) })
	e.saveValue(e.p, z)
	e.p.drop(y)
	now := cpu()
	if e.mode == terminal {
		out.output = e.slotOutput(z.x, i)
	} else {
		out.output = e.p.output(z.x, i, e.addr, e.coins)
	}
	out.release = cpu() - now
	e.p.drop(z)
	out.audit = e.audit
	out.total = cpu() - t
	if e.h.n == 65536 && e.mode == generic {
		check(out.load.aut == 155 && out.load.matrix == 2296 && out.load.outer == 189, "load counts")
		check(out.mult.aut == 290 && out.mult.DD == 292 && out.mult.outer == 324 && out.mult.matrix == 4594 && out.mult.scalar == 24, "multiplication counts")
	}
	return out
}

// Reduce the two value shares modulo t. They are already in the
// evaluation basis of t on the first limbs. This gives additive slot
// shares for a final output, not a memory for another multiplication.
func (e *denseEvaluator) slotOutput(z poly, server int) poly {
	b := e.t
	a := b.copy(z[:b.size()])
	b.shift(a, e.coins)
	for k, f := range b.f {
		w := b.limb(a, k)
		for j, v := range w {
			w[j] = f.mul(v, 1)
		}
	}
	var c composer
	out := make(poly, b.n)
	for j, s := range e.h.slot {
		x := b.compose(a, reversed(j, b.n), true, &c)
		if server == 0 {
			x.Neg(x)
		}
		out[s] = modU(x, 257)
	}
	b.put(a)
	return out
}

func denseRun(logN int, mode schedule) {
	start := cpu()
	v := makeDense(logN, mode)
	constants := cpu() - start
	var val validator
	start = cpu()
	units := v.setup(&val)
	keys := cpu() - start
	t := fresh()
	n := v.h.n
	x, y := t.small(n, 3), t.small(n, 3)
	z := make(ints, n)
	for j := range z {
		z[j] = x[j] * y[j]
	}
	start = cpu()
	cx, cy := v.encrypt(x), v.encrypt(y)
	enc := cpu() - start
	printHeader(string(mode), n, n, v.t, v.p, v.q, constants, keys, enc, v.publicPairs, 1)
	for i, M := range v.maps {
		if M == nil {
			continue
		}
		fmt.Printf("matrix id=%d baby=%d giant=%d\n", i, len(M.baby), len(M.giant))
	}
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	var want []poly
	if mode != generic {
		w := v.h.encode(v.tp, y)
		zref := v.p.embed(z)
		if mode == terminal {
			v.p.put(zref)
			u := v.h.encode(v.tp, x)
			zref = v.p.mul(u, w)
			v.p.put(u)
		}
		want = []poly{w, zref}
	}
	for i := 0; i < 2; i++ {
		e := denseEvaluator{denseProgram: v, coins: shifts(key)}
		e.tag = val.observe(i)
		if mode == generic {
			e.vector = audit.observe(i, y, z)
		} else {
			e.vector = audit.observePoly(i, want)
		}
		res[i] = e.run(i, units[i], cx, cy)
		res[i].report(i)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, n)
}
