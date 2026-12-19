// Kim Construction 1. The public keys and both encrypted connectors
// are identical across paired and directional executions (Section 3).
package main

import (
	"fmt"
	"math/big"
)

type traceProgram struct {
	*tensorProgram
	rotations [2][][]automorphism
	scale     [2]poly
	addresses [2][]int
}

func makeTrace() *traceProgram {
	axes := []axis{makeAxis(2, 512, 5, 1, 1, nil), makeAxis(3, 243, 4, 1, 256, nil)}
	a := &traceProgram{tensorProgram: tensorBase(axes)}
	for j, z := range axes {
		a.scale[j] = a.q.scalars(new(big.Int).ModInverse(big.NewInt(int64(z.m)), a.q.M))
		for i := 0; i < 162; i++ {
			a.addresses[j] = append(a.addresses[j], z.stride*i)
		}
	}
	return a
}

func (a *traceProgram) memory(kind int, x ints) ints {
	dst := make(ints, a.q.n)
	for i, v := range x {
		dst[a.addresses[kind][i]] = v
	}
	return dst
}

func (a *traceProgram) connector(kind int, x ints) ints {
	dst := make(ints, a.q.n)
	f := a.axes[kind]
	for i, v := range x {
		off := a.addresses[1-kind][i]
		addPower(dst[off:], f, -i, v)
		addPower(dst[off:], f, -i+(i/f.h+1)*f.h, -v)
	}
	return dst
}

type memories [2]state
type connectors [2]input

func (a *traceProgram) encryptBoth(x ints) connectors {
	var out connectors
	for i := range out {
		out[i] = a.encryptPolynomial(a.connector(i, x))
	}
	return out
}

func (a *traceProgram) setup(val *validator) (u [2]memories) {
	t := fresh()
	sk, makeKey := a.commonKeys(val, t)
	q := a.q
	ones := make(ints, 162)
	for i := range ones {
		ones[i] = 1
	}
	for j, f := range a.axes {
		g := []int{1, 1}
		key := func(z int) automorphism { g[j] = z; return makeKey(g) }
		a.rotations[j] = append(a.rotations[j], []automorphism{key(f.m - 1)})
		for step := 1; step < f.n/2; step *= f.p {
			row := []automorphism{key(f.power(step))}
			if j == 1 {
				row = append(row, key(f.power(2*step)))
			}
			a.rotations[j] = append(a.rotations[j], row)
		}
		first := state{q.uniform(t), q.uniform(t)}
		other := state{q.copy(first.x), q.copy(first.tag)}
		unit := q.embed(a.memory(j, ones))
		q.add(other.x, unit)
		q.acc(other.tag, unit, sk)
		q.put(unit)
		u[0][j] = first
		u[1][j] = other
	}
	check(a.publicPairs == 18, "trace key count")
	return
}

func (a *traceProgram) path(e *tensorEvaluator, kind int, source state, c input) state {
	q := a.q
	x := e.base(source, c)
	// Both cosets of a ternary step use the SAME pre-update value.
	for _, row := range a.rotations[kind] {
		y := e.rotate(x, row[0])
		if len(row) == 2 {
			z := e.rotate(x, row[1])
			q.plus(y, z)
			q.drop(z)
		}
		q.plus(x, y)
		q.drop(y)
	}
	q.scale(x.x, a.scale[kind])
	q.scale(x.tag, a.scale[kind])
	e.matrix++
	e.save(q, 0, x)
	return x
}

// The mode indicates the source type of the multiplication. Its load
// has the opposite source. Mode 2 keeps both representations.
func chosen(kind, mode int) bool { return mode == 2 || kind == mode }

func (a *traceProgram) server(e *tensorEvaluator, i, mode int, u memories, cx, cy connectors) result {
	start := cpu()
	var y, z memories
	var out result
	out.load = e.measure(func() {
		for j := 0; j < 2; j++ {
			if chosen(j, mode) {
				y[j] = a.path(e, 1-j, u[1-j], cy[1-j])
			}
		}
	})
	for j := 0; j < 2; j++ {
		if chosen(j, mode) {
			e.saveValue(a.q, y[j])
		}
	}
	out.mult = e.measure(func() {
		for j := 0; j < 2; j++ {
			if chosen(1-j, mode) {
				z[j] = a.path(e, 1-j, y[1-j], cx[1-j])
			}
		}
	})
	for j := 0; j < 2; j++ {
		if chosen(1-j, mode) {
			e.saveValue(a.q, z[j])
			a.q.drop(y[1-j])
		}
	}
	now := cpu()
	kind := 0
	if mode == 0 {
		kind = 1
	}
	out.output = a.q.output(z[kind].x, i, a.addresses[kind], e.releaseCoins())
	out.release = cpu() - now
	for j := 0; j < 2; j++ {
		if chosen(1-j, mode) {
			a.q.drop(z[j])
		}
	}
	out.audit = e.audit
	out.total = cpu() - start
	check(out.mult.aut == []int{8, 9, 17}[mode] && out.mult.DD == []int{10, 11, 21}[mode] && out.mult.matrix == []int{1, 1, 2}[mode], "C1 counts")
	return out
}

func traceRun(mode int) {
	const slots = 162
	start := cpu()
	a := makeTrace()
	constants := cpu() - start
	var val validator
	start = cpu()
	units := a.setup(&val)
	setup := cpu() - start
	t := fresh()
	x, y := t.small(slots, 3), t.small(slots, 3)
	z := make(ints, slots)
	for i := range z {
		z[i] = x[i] * y[i]
	}
	start = cpu()
	var cx, cy connectors
	pairs := 4
	if tunedTensor && mode != 2 {
		pairs = 2
		cx[mode] = a.encryptPolynomial(a.connector(mode, x))
		cy[1-mode] = a.encryptPolynomial(a.connector(1-mode, y))
	} else {
		cx, cy = a.encryptBoth(x), a.encryptBoth(y)
	}
	enc := cpu() - start
	printHeader([]string{"ab", "ba", "paired"}[mode], a.q.n, slots, nil, a.p, a.q, constants, setup, enc, a.publicPairs, pairs)
	expected := []ints{}
	for j := 0; j < 2; j++ {
		if chosen(j, mode) {
			expected = append(expected, a.memory(j, y))
		}
	}
	for j := 0; j < 2; j++ {
		if chosen(1-j, mode) {
			expected = append(expected, a.memory(j, z))
		}
	}
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := 0; i < 2; i++ {
		e := tensorEvaluator{tensorProgram: a.tensorProgram, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, expected...)
		res[i] = a.server(&e, i, mode, units[i], cx, cy)
		res[i].report(i)
		fmt.Printf("rounding server=%d extra_shifts=%d\n", i, e.exceptional)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, slots)
}
