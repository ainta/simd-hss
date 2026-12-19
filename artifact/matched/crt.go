package main

import (
	"math/big"
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// A centered integer base change is common to BKS rounding and the
// synchronized lifts. Known common primes can be copied as-is.
type baseChange struct {
	from, to *basis
	frac     []uint64
	sh       int
	rows     []poly
	wide     []poly
	packed   []poly
	overlap  []int
}

func newChange(p, q *basis) *baseChange {
	check(p.n == q.n, "degree in change of basis")
	c := &baseChange{from: p, to: q, sh: 56}
	for _, m := range p.mod {
		c.sh = min(c.sh, bits.Len64(m)-2)
	}
	for _, m := range p.mod {
		r, _ := bits.Div64(1<<c.sh, 0, m)
		c.frac = append(c.frac, r)
	}
	for _, f := range q.f {
		w := make(poly, 0, len(p.mod)+1)
		same := -1
		for j, v := range p.quot {
			if p.mod[j] == f.m {
				same = j
			}
			w = append(w, f.mont(modU(v, f.m)))
		}
		w = append(w, f.mont((f.m-modU(p.M, f.m))%f.m))
		c.rows = append(c.rows, w)
		var wide poly
		if hasIFMA && f.m > 1<<30 {
			wide = make(poly, len(w))
			scale := f.mont((1 << 40) % f.m)
			for j, v := range w {
				wide[j] = f.mul(v, scale)
			}
		}
		c.wide = append(c.wide, wide)
		c.overlap = append(c.overlap, same)
	}
	if hasIFMA {
		c.packed = make([]poly, len(q.mod))
		for k := 0; k+4 <= len(q.mod); {
			width := len(p.f) + 1
			g := make(poly, (width+2)*4)
			good := true
			for h := 0; h < 4; h++ {
				if c.overlap[k+h] >= 0 || c.wide[k+h] == nil {
					good = false
					break
				}
				for i, w := range c.wide[k+h] {
					g[4*i+h] = w
				}
				g[4*width+h] = q.f[k+h].m
				g[4*width+4+h] = -q.f[k+h].mr
			}
			if good {
				c.packed[k] = g
				k += 4
			} else {
				k++
			}
		}
	}
	return c
}

type composer struct {
	v, tmp, a big.Int
}

func (b *basis) compose(x poly, j int, center bool, s *composer) *big.Int {
	s.v.SetUint64(0)
	for i, f := range b.f {
		u := ring.MRed(x[i*b.n+j], b.inv[i], f.m, f.mr)
		s.tmp.Mul(s.a.SetUint64(u), b.quot[i])
		s.v.Add(&s.v, &s.tmp)
	}
	s.v.Mod(&s.v, b.M)
	if center && s.v.Cmp(b.half) > 0 {
		s.v.Sub(&s.v, b.M)
	}
	return &s.v
}

func (c *baseChange) coeffs(x poly) poly {
	a, b := c.from, c.to
	check(len(x) == a.size(), "CRT input size")
	y := b.take()
	c.tiles(x, y)
	return y
}

// The caller retains x. The output is in the target evaluation basis.
func (c *baseChange) lift(x poly, t *tape) poly {
	a := c.from.copy(x)
	if t != nil {
		c.from.shift(a, t)
	}
	c.from.inverse(a)
	y := c.coeffs(a)
	c.from.put(a)
	c.to.forward(y)
	return y
}

// q=p*delta. Round a coefficient to the closest multiple of delta,
// divide by delta in R_p, and lift its centered representative into R_q.
type bksRound struct {
	q, p, d *basis
	dp, pd  *baseChange
	inv     poly
}

func newRound(q, p, d *basis) *bksRound {
	check(new(big.Int).Mul(p.M, d.M).Cmp(q.M) == 0, "BKS modulus split")
	for i, v := range append(append([]uint64{}, p.mod...), d.mod...) {
		check(q.mod[i] == v, "round limb order")
	}
	inv := new(big.Int).ModInverse(d.M, p.M)
	return &bksRound{q, p, d, newChange(d, p), newChange(p, d), p.scalars(inv)}
}

func (r *bksRound) inPlace(z poly) {
	r.shifted(z, nil)
}

func (r *bksRound) shifted(z poly, t *tape) {
	r.q.inverse(z)
	if t != nil {
		r.q.translate(z, t)
	}
	v := r.dp.coeffs(z[r.p.size():])
	x := z[:r.p.size()]
	r.p.sub(x, v)
	r.p.put(v)
	r.p.scale(x, r.inv)
	extra := r.pd.coeffs(x)
	copy(z[len(x):], extra)
	r.d.put(extra)
	r.q.forward(z)
}
