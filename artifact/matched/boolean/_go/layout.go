package main

import "math/big"

// Each run has one layout. Layout 0 reproduces the published conductors.
var booleanLayout int

func traceLayout() *traceProgram {
	check(booleanLayout >= 0 && booleanLayout <= 4, "C1 layout")
	M := []int{512, 256, 128, 512, 256}[booleanLayout]
	p, m, g := 3, 243, 4
	if booleanLayout == 3 {
		m = 81
	}
	if booleanLayout == 4 {
		p, m, g = 5, 125, 2
	}
	axes := []axis{makeAxis(2, M, 5, 1, 1, nil), makeAxis(p, m, g, 1, M/2, nil)}
	a := &traceProgram{tensorProgram: tensorBase(axes)}
	for j, f := range axes {
		a.scale[j] = a.q.scalars(new(big.Int).ModInverse(bigU(uint64(f.m)), a.q.M))
		for i := 0; i < min(axes[0].n, axes[1].n); i++ {
			a.addresses[j] = append(a.addresses[j], f.stride*i)
		}
	}
	return a
}

// First take the +/- trace. The remaining quotient of the unit group
// has order n/2. For 125 its radix sequence is 2,5,5. Within one
// trace step every conjugate has to use the same source memory.
func (a *traceProgram) setupBits(v *validator, mode int) [2]state {
	t := fresh()
	sk, makeKey := a.commonKeys(v, t)
	for j, f := range a.axes {
		if !chosen(j, mode) {
			continue
		}
		g := []int{1, 1}
		key := func(z int) automorphism { g[j] = z; return makeKey(g) }
		a.rotations[j] = append(a.rotations[j], []automorphism{key(f.m - 1)})
		for step := 1; step < f.n/2; {
			radix := f.p
			if f.p == 5 && step == 1 {
				radix = 2
			}
			check((f.n/2)%(step*radix) == 0, "trace radices")
			var row []automorphism
			for d := 1; d < radix; d++ {
				row = append(row, key(f.power(step*d)))
			}
			a.rotations[j] = append(a.rotations[j], row)
			step *= radix
		}
	}
	return a.q.unit(sk, t)
}

func (a *traceProgram) pathBits(e *tensorEvaluator, kind int, source state, c input) state {
	q := a.q
	x := e.base(source, c)
	for _, row := range a.rotations[kind] {
		y := e.rotate(x, row[0])
		for _, k := range row[1:] {
			z := e.rotate(x, k)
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

func tensorLayout() []axis {
	check(booleanLayout >= 0 && booleanLayout <= 2, "C2 layout")
	axes := kimAxes()
	if booleanLayout == 1 {
		axes[0] = makeAxis(3, 27, 2, 3, 1, []int{0, 1, 3, 7, 8})
	}
	if booleanLayout == 2 {
		axes[1] = makeAxis(5, 5, 2, 2, 54, []int{0, 1})
	}
	for j := 1; j < len(axes); j++ {
		axes[j].stride = axes[j-1].stride * axes[j-1].n
	}
	return axes
}

func tensorCheck(t *tensorProgram) (int, int) {
	rotations, weights := 1, 0
	for _, p := range t.projectors {
		rotations += p.axis.baby + len(p.blocks) - 2
		weights += p.count
	}
	return rotations, weights
}
