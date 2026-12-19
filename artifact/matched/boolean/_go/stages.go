package main

import "fmt"

// The two input transforms need different coefficient bounds. Only
// the first sees a Boolean coefficient vector. Choose prefixes of the
// full p and q bases independently, keeping the same secret polynomial.
// Each transition reads a live state exactly once, with a new common
// translation of each component. The base product targets the full p.
type bitStages struct {
	early         [2]*denseProgram
	common, tail  *denseProgram
	inputs        [2]*baseChange // unit or interpolated memory to the full q
	middle, reset *baseChange
	pools         map[*denseProgram][]poly
}

func compileStages(p plan, sizes []int) (*residueProgram, *bitStages) {
	if len(sizes) == 0 {
		return p.compile(), nil
	}
	check(len(sizes) == 4 && len(p.factors) == 1 && len(p.blocks) == 2, "stage profile")
	p.blocks = []int{2} // compile the two output transforms
	r := p.compile()
	c := r.common
	s := &bitStages{common: c, tail: r.parts[0], pools: make(map[*denseProgram][]poly)}
	for i := range s.early {
		np, nq := sizes[2*i], sizes[2*i+1]
		check(np > 0 && np <= len(p.P) && nq > np && nq <= len(p.Q), "stage widths")
		b := newBasis(p.n, p.P[:np], neg(p.n))
		q := newBasis(p.n, p.Q[:nq], neg(p.n))
		z := &denseProgram{mode: generic, h: c.h, t: c.t, p: b, q: q, ps: q.scalars(b.M), perLevel: true}
		z.pq, z.qp = newChange(b, q), newChange(q, b)
		z.maps[i] = makeMatrix(c.h, p.groups[i], c.t, b)
		z.maps[i].prepareRows(b)
		s.early[i] = z
		s.inputs[i] = newChange(b, c.q)
		fmt.Printf("stage index=%d p=%d q=%d plimbs=%d qlimbs=%d\n", i, b.M.BitLen(), q.M.BitLen(), np, nq)
	}
	s.middle = newChange(s.early[0].p, s.early[1].p)
	s.reset = newChange(s.tail.t, s.early[0].p)
	return r, s
}

// Each stage uses its own pool of public uniform bases in the leveled
// scheme. Move to a pool only on a fresh secret. The fixed-key variant
// samples every evaluation-key base independently.
func (s *bitStages) selectBasis(k *keyStream, a *denseProgram) {
	check(k.cursor == 0, "mid-key change of modulus")
	k.a.q.put(k.s)
	s.pools[k.a] = k.open
	k.a = a
	k.open = s.pools[a]
	k.s = a.q.embed(k.secret)
}

func (s *bitStages) images(k *keyStream) level {
	l := k.fixedImages()
	if s != nil {
		for i, d := range s.early {
			s.selectBasis(k, d)
			l.maps[i] = k.fixedImages().maps[i]
		}
		s.selectBasis(k, s.common)
	}
	return l
}

func (s *bitStages) generate(k *keyStream, pre, post bool, v *validator) level {
	if s == nil || !pre {
		return k.level(pre, post, v)
	}
	var head [2]linear
	for j, d := range s.early {
		s.selectBasis(k, d)
		head[j] = k.linear(j, v)
	}
	s.selectBasis(k, s.common)
	l := k.level(false, post, v)
	copy(l.maps[:2], head[:])
	return l
}

func (s *bitStages) size(k *keyStream) (int64, int) {
	if s == nil {
		return k.bytes(), k.a.publicPairs
	}
	check(k.a == s.common, "last basis")
	s.pools[k.a] = k.open
	pairs, bytes := 0, int64(0)
	for _, d := range []*denseProgram{s.early[0], s.early[1], s.common} {
		pairs += d.publicPairs
		words := d.publicPairs + len(s.pools[d])
		if !k.shared {
			words = 2 * d.publicPairs
		}
		bytes += int64(words) * int64(8*d.q.size())
		fmt.Printf("pool limbs=%d bodies=%d bases=%d\n", len(d.q.mod), d.publicPairs, words-d.publicPairs)
	}
	return bytes, pairs
}

func (s *bitStages) evaluate(e *denseEvaluator, x state, c input, l level, pre bool) memory {
	start := 0
	if pre {
		e.denseProgram = s.early[0]
		low := e.expand(x, e.maps[0], l.maps[0])
		for j := range low {
			low[j] = e.takeState(s.middle, low[j])
			e.inner += 2
		}
		e.denseProgram = s.early[1]
		x = e.combine(low, l.maps[1])
		start = 1
	}
	e.denseProgram = s.tail
	into := s.inputs[start]
	a := state{e.change(into, x.x), e.change(into, x.tag)}
	e.inner += 2
	if pre {
		into.from.drop(x)
	}
	z := state{e.dec(a, c.value), e.dec(a, c.tag)}
	e.q.drop(a)
	e.save(e.p, l.input.id, z)
	y := e.expand(z, e.maps[2], l.maps[2])
	e.p.drop(z)
	w := e.finish(y, l.maps[3])
	out := e.takeState(s.reset, w)
	e.reset++
	e.save(s.reset.to, l.maps[3].giant.id, out)
	return memory{out}
}
