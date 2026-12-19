package main

import "math/big"

// Reference for the logarithmic construction. Between operations both
// state components are in coefficient order. Only the bases, ciphertexts,
// and dense public multipliers use NTT order. The evaluator has no access
// to the secret used by setup.
type imageID struct {
	kind           byte
	stride, offset int
}

func (k imageID) mapping(n int) scatter {
	switch k.kind {
	case 's': // automorphism key uses the inverse substitution
		return sigmaMap(n, int(pow(uint64(k.stride), uint64(n-1), uint64(2*n))))
	case 'r':
		return rowKey(n, k.stride, k.offset)
	case 'd':
		return evenOddKey(n, k.stride, k.offset)
	}
	panic("unknown key image")
}

type logProgram struct {
	n              int
	t, p, q        *basis
	pq, qp, tp, tq *baseChange
	ps             poly
	pk             cipher
	keys           map[imageID]cipher
	inv            map[int]poly
	public         map[phase][]poly
}

type logEvaluator struct {
	*logProgram
	coins                                           *tape
	switches, products, dense, inner, outer, resets int
	collect                                         bool
}

// The compilation pass visits the same public instructions as the two
// evaluations. It registers key images but never samples a secret.
func (e *logEvaluator) linear(z state, g scatter) state {
	if e.collect {
		return state{}
	}
	return state{g.apply(e.p, z.x), g.apply(e.p, z.tag)}
}
func (e *logEvaluator) plus(a, b state) state {
	if e.collect {
		return state{}
	}
	y := state{e.p.copy(a.x), e.p.copy(a.tag)}
	e.p.plus(y, b)
	return y
}
func (e *logEvaluator) minus(a, b state) state {
	if e.collect {
		return state{}
	}
	y := state{e.p.copy(a.x), e.p.copy(a.tag)}
	e.p.sub(y.x, b.x)
	e.p.sub(y.tag, b.tag)
	return y
}

// Exact division is used only when the integer difference is divisible.
// Each individual share is multiplied by the inverse modulo p.
func (e *logEvaluator) div(z state, d int) state {
	if e.collect {
		if e.inv[d] == nil {
			e.inv[d] = e.p.scalars(new(big.Int).ModInverse(big.NewInt(int64(d)), e.p.M))
		}
		return z
	}
	e.p.scale(z.x, e.inv[d])
	e.p.scale(z.tag, e.inv[d])
	return z
}

func (e *logEvaluator) halves(z, sign state, d int) (state, state) {
	u := e.div(e.plus(z, sign), 2)
	v := e.div(e.minus(z, sign), 2)
	return u, e.linear(v, shiftMap(e.n, -d))
}

func (e *logEvaluator) widen(z state) state {
	lift := func(x poly) poly {
		v := e.p.copy(x)
		e.p.translate(v, e.coins)
		y := e.pq.coeffs(v)
		e.p.put(v)
		e.q.forward(y)
		return y
	}
	e.inner += 2
	return state{lift(z.x), lift(z.tag)}
}

func (e *logEvaluator) decrypt(x state, k cipher) poly {
	t := e.q.dot2(x, k)
	e.q.inverse(t)
	e.q.translate(t, e.coins)
	y := e.qp.coeffs(t)
	e.q.put(t)
	e.outer++
	return y
}

// Batch the inner lift for all switch terms with the same operand.
func (e *logEvaluator) terms(z state, ids ...imageID) []poly {
	e.switches += len(ids)
	out := make([]poly, len(ids))
	if e.collect {
		for _, id := range ids {
			e.keys[id] = cipher{}
		}
		return out
	}
	a := e.widen(z)
	for i, id := range ids {
		out[i] = e.decrypt(a, e.keys[id])
	}
	e.q.drop(a)
	return out
}

func (e *logEvaluator) sigma(z state, g int) state {
	g &= 2*e.n - 1
	if g == 1 {
		return z
	}
	tag := e.terms(z, imageID{'s', g, 0})[0]
	return e.linear(state{z.x, tag}, sigmaMap(e.n, g))
}

// The authenticated input has width L/2 at stride L. Split the target
// secret into two equal blocks so column products have no carry.
func (e *logEvaluator) narrowSign(z state, L int) state {
	v := e.terms(z, imageID{'r', L, 0}, imageID{'r', L, L / 2})
	if e.collect {
		return state{}
	}
	sign := rowSign(e.n, L)
	tag := sign.apply(e.p, v[0])
	e.p.add(tag, shiftMap(e.n, L/2).apply(e.p, sign.apply(e.p, v[1])))
	return state{sign.apply(e.p, z.x), tag}
}

func (e *logEvaluator) double(z state, L int) state {
	v := e.terms(z, imageID{'d', L, 0}, imageID{'d', L, 1})
	if e.collect {
		return state{}
	}
	even := doubleMap(e.n, L, 0)
	tag := even.apply(e.p, v[0])
	e.p.add(tag, doubleMap(e.n, L, 1).apply(e.p, v[1]))
	return state{even.apply(e.p, z.x), tag}
}

func (e *logEvaluator) reverse(z state, B int) state {
	if B <= 2 {
		return z
	}
	u, v := e.halves(z, e.sigma(z, e.n+1), 1)
	branch := func(x state) state {
		for h := 1; h < B/2; h *= 2 {
			a, b := e.halves(x, e.narrowSign(x, 2*h), 2*h)
			x = e.plus(e.double(a, 4*h), e.linear(e.double(b, 4*h), shiftMap(e.n, 1)))
		}
		return x
	}
	return e.plus(branch(u), e.linear(branch(v), shiftMap(e.n, B/2)))
}

// Given z and J_D z, form J_{2D} z using four switch terms. A shift
// by 2D anticommutes with J_{2D} and is inside the first sign.
func (e *logEvaluator) advance(z, sign state, D int) state {
	u, v := e.halves(z, sign, D)
	a, b := imageID{'r', 2 * D, 0}, imageID{'r', 2 * D, D}
	x, y := e.terms(u, a, b), e.terms(v, a, b)
	if e.collect {
		return state{}
	}
	tau := rowSign(e.n, 2*D)
	e.p.sub(x[0], shiftMap(e.n, 2*D).apply(e.p, y[1]))
	e.p.add(x[1], y[0])
	tag := tau.apply(e.p, x[0])
	e.p.add(tag, shiftMap(e.n, D).apply(e.p, tau.apply(e.p, x[1])))
	return state{tau.apply(e.p, z.x), tag}
}

func (e *logEvaluator) dft(z state, B, sign int, finalSign bool) (state, state) {
	z = e.reverse(z, B)
	j := e.sigma(z, e.n+1)
	for h := 1; h < B; h *= 2 {
		u, v := e.halves(z, j, h)
		if h > 1 {
			v = e.sigma(v, 1+sign*(e.n/h))
		}
		a := e.plus(u, v)
		b := e.linear(e.minus(u, v), shiftMap(e.n, h))
		z = e.plus(a, b)
		if 2*h < B || finalSign {
			j = e.advance(z, e.minus(a, b), h)
		}
	}
	if !finalSign {
		return z, state{}
	}
	return z, j
}
