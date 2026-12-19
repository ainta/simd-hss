package main

import (
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// For one polynomial, each coefficient of the centered cut needs a uniform
// marginal conditional on all earlier calls. A fresh scalar suffices. Draw
// independent residues, after inverse NTT, to obtain one uniform CRT scalar.
// This saves the full random polynomial. Never reuse a scalar in a later lift.
func (c *baseChange) scalarLift(x poly, coins *tape) poly {
	return c.scalarLiftOwned(c.from.copy(x), coins)
}

// For a final use, invert the live buffer in place. In the large ring
// copying a single numerator would otherwise move another 14.5 MiB.
func (c *baseChange) scalarLiftOwned(v poly, coins *tape) poly {
	a, b := c.from, c.to
	a.inverse(v)
	a.translate(v, coins)
	y := c.coeffs(v)
	a.put(v)
	b.forward(y)
	return y
}
func (e *denseEvaluator) consume(c *baseChange, x poly) poly {
	if e.compact {
		return c.scalarLiftOwned(x, e.coins)
	}
	out := c.lift(x, e.coins)
	c.from.put(x)
	return out
}
func (e *denseEvaluator) takeState(c *baseChange, x state) state {
	return state{e.consume(c, x.x), e.consume(c, x.tag)}
}

func (a *basis) translate(v poly, coins *tape) {
	for i, m := range a.mod {
		mask := uint64(1)<<bits.Len64(m) - 1
		r := coins.word() & mask
		for r >= m {
			r = coins.word() & mask
		}
		u := a.limb(v, i)
		for j := range u {
			u[j] = ring.CRed(u[j]+r, m)
		}
	}
}

func (e *denseEvaluator) change(c *baseChange, x poly) poly {
	if e.compact {
		return c.scalarLift(x, e.coins)
	}
	return c.lift(x, e.coins)
}

// The two products in each component have a common Montgomery radix.
// m < 2^60 guarantees x*b + y*a < 2^64*m. One reduction is exact.
func (q *basis) dot2(x state, c cipher) poly {
	z := q.take()
	for i, f := range q.f {
		d, u, v, a, b := q.limb(z, i), q.limb(x.x, i), q.limb(x.tag, i), q.limb(c.a, i), q.limb(c.b, i)
		for j := range d {
			h, l := bits.Mul64(u[j], b[j])
			s, t := bits.Mul64(v[j], a[j])
			lo, carry := bits.Add64(l, t, 0)
			cut, _ := bits.Mul64(lo*f.mr, f.m)
			d[j] = ring.CRed(h+s+carry+f.m-cut, f.m)
		}
	}
	return z
}

func (b *basis) addPermuted(z, x poly, idx []int) {
	for i, f := range b.f {
		d, v := b.limb(z, i), b.limb(x, i)
		for j, k := range idx {
			d[j] = ring.CRed(d[j]+v[k], f.m)
		}
	}
}

// A single group of giant steps ends at one tag key. Permute and sum
// the numerators in R_q before one final lift. The bound on the absolute
// displacement of the sum is at most the sum of the individual bounds.
type giants struct {
	value, tag poly
}

func (e *denseEvaluator) newGiants() giants {
	if e.compact {
		return giants{e.p.zero(), e.q.zero()}
	}
	return giants{e.p.zero(), e.p.zero()}
}

func (e *denseEvaluator) accumulate(g giants, z state, k edge, i int) {
	if !e.compact {
		e.giant(state{g.value, g.tag}, z, k, i)
		return
	}
	rot := k.images[i]
	e.p.addPermuted(g.value, z.x, rot.idx)
	a := e.takeState(e.pq, z)
	e.inner += 2
	tag := e.q.dot2(a, rot.ct)
	e.q.addPermuted(g.tag, tag, rot.idx)
	e.q.drop(a)
	e.q.put(tag)
	e.aut++
	e.DD++
}

func (e *denseEvaluator) finalize(g giants, id int) state {
	y := state{g.value, g.tag}
	if e.compact {
		y.tag = e.consume(e.qp, g.tag)
		e.outer++
	}
	e.save(e.p, id, y)
	return y
}

// The last pass is the same identity, with both components lifted into
// the auxiliary ring. Only the complete sum needs a value lift and a tag lift.
func (e *denseEvaluator) finishBlocks(baby []state, k edge) state {
	q, t, M := e.q, e.t, e.maps[3]
	sum := q.empty()
	rows := e.rows(q, M, baby)
	for j := range M.rows {
		z := rows(0, j)
		rot := k.images[j]
		tag := q.dot2(z, rot.ct)
		q.addPermuted(sum.x, z.x, rot.idx)
		q.addPermuted(sum.tag, tag, rot.idx)
		q.drop(z)
		q.put(tag)
		e.DD++
		e.aut++
	}
	for _, x := range baby {
		q.drop(x)
	}
	y := e.takeState(e.qt, sum)
	e.outer += 2
	e.save(t, k.id, y)
	return y
}
