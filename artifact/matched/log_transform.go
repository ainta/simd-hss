package main

import "math/big"

// axis 0,1,2 is a short public diagonal of the quadratic chirp.
// axis 3 is its single negacyclic convolution. Values at setup are
// computed modulo t and lifted as centered integers into R_p.
type phase struct{ sign, linear, axis int }

func (p *logProgram) makePhase(arg phase) []poly {
	n := p.n
	B := 1 << ((bitsOfPower(n) + 1) / 2)
	Q := n / B
	sign, a := arg.sign, arg.linear
	size := B
	if arg.axis == 1 || arg.axis == 2 {
		size = Q
	}
	if arg.axis == 3 {
		size = n
	}
	// Each component of the public diagonal is a power of the
	// corresponding factor's primitive 2N-th root. Center jointly.
	table := p.t.zero()
	for k, f := range p.t.f {
		root := p.t.ft[k].(*negacyclic).root
		scale := uint64(1)
		if arg.axis == 3 && sign < 0 {
			scale = pow(uint64(n), f.m-2, f.m)
		}
		for j := 0; j < size; j++ {
			h := j
			if arg.axis == 1 || arg.axis == 2 {
				h = reversed(j, size)
			}
			var exp int
			switch arg.axis {
			case 0:
				exp = sign*(1-B)*h*h + a*h
			case 1:
				exp = sign*B*(B-1)*h*h + a*B*h
			case 2:
				exp = sign * B * h * h
			case 3:
				exp = -sign*h*h - h
			}
			v := pow(root, uint64(exp&(2*n-1)), f.m)
			table[k*n+j] = f.mul(f.mont(v), scale)
		}
	}
	lift := p.tp.coeffs(table)
	p.t.put(table)
	if arg.axis == 3 {
		p.p.forward(lift)
		return []poly{lift}
	}
	// DFT of a length-size vector of integer columns. The transform
	// uses monomial roots in Z[Y]/(Y^(N/size)+1).
	w := p.p.zero()
	for k, m := range p.p.mod {
		src, dst := p.p.limb(lift, k), p.p.limb(w, k)
		for j := 0; j < size; j++ {
			for i := 0; i < size; i++ {
				h := (j + (2*n/size)*i*j) & (2*n - 1)
				pos := h & (n - 1)
				v := src[i]
				if h >= n {
					v = m - v
				}
				dst[pos] += v
				if dst[pos] >= m {
					dst[pos] -= m
				}
			}
		}
	}
	p.p.put(lift)
	wj := rowSign(n, size).apply(p.p, w)
	p.p.forward(w)
	p.p.forward(wj)
	return []poly{w, wj}
}

func (e *logEvaluator) publicProduct(z state, id phase, index int) state {
	e.dense++
	if e.collect {
		if e.public[id] == nil {
			e.public[id] = e.makePhase(id)
		}
		return state{}
	}
	mul := func(v poly) poly {
		a := e.p.copy(v)
		e.p.forward(a)
		b := e.p.mul(a, e.public[id][index])
		e.p.put(a)
		e.p.inverse(b)
		return b
	}
	return state{mul(z.x), mul(z.tag)}
}

// Cyclic convolution of the short columns from two negacyclic products.
// Y=X^B. The two signs isolate the terms with one extra factor of Y.
func (e *logEvaluator) periodic(z state, id phase, B int) state {
	u, j := e.dft(z, B, 1, true)
	a := e.publicProduct(u, id, 0)
	b := e.publicProduct(j, id, 1)
	sign := e.sigma(b, e.n+1)
	for h := 1; h < B; h *= 2 {
		sign = e.advance(b, sign, h)
	}
	lo, hi := e.halves(a, sign, B)
	v, _ := e.dft(e.plus(lo, hi), B, -1, false)
	return e.div(v, B*B)
}

func (e *logEvaluator) diagonal(z state, sgn, a int) state {
	n := e.n
	B := 1 << ((bitsOfPower(n) + 1) / 2)
	z = e.periodic(z, phase{sgn, a, 0}, B)
	high := func(z state, axis int) state {
		z = e.reverse(z, n)
		z = e.periodic(z, phase{sgn, a, axis}, n/B)
		return e.reverse(z, n)
	}
	z = high(z, 1)
	z = e.sigma(z, 1+B)
	z = high(z, 2)
	return e.sigma(z, int(pow(uint64(1+B), uint64(n-1), uint64(2*n))))
}

func (e *logEvaluator) chirp(z state, sign int) state {
	z = e.diagonal(z, sign, min(sign, 0))
	z = e.publicProduct(z, phase{sign, 0, 3}, 0)
	return e.diagonal(z, sign, max(sign, 0))
}

func (e *logEvaluator) instruction(y state, x input) state {
	u := e.chirp(y, -1)
	var z state
	e.products++
	if !e.collect {
		a := e.widen(u)
		z = state{e.decrypt(a, x.value), e.decrypt(a, x.tag)}
		e.q.drop(a)
	}
	z = e.chirp(z, 1)
	// t divides p. Project both components exactly onto their first
	// limbs, then center under one fresh common shift per component.
	e.resets++
	if e.collect {
		return z
	}
	restore := func(v poly) poly {
		a := e.t.copy(v[:e.t.size()])
		e.t.translate(a, e.coins)
		out := e.tp.coeffs(a)
		e.t.put(a)
		return out
	}
	return state{restore(z.x), restore(z.tag)}
}

func logCounts(lg int) (terms, limit int) {
	// For a one-bit reversal the implementation uses no switch.
	for _, upper := range []bool{false, true} {
		r := func(d int) int {
			if d == 1 && !upper {
				return 0
			}
			return 1 + 12*(d-1)
		}
		p := func(d int) int { return 2*r(d) + 14*d - 3 }
		v := 4 * (p((lg+1)/2) + 2*p(lg/2) + 4*r(lg) + 2)
		if upper {
			limit = v
		} else {
			terms = v
		}
	}
	return
}

// Use the paper's V bound at every decryption. Here input pairs and
// switch images are supplied directly, and no bridge error is present.
// The two resets have heights 3 and 9. Only the second result is released.
func (p *logProgram) certificate(terms int) int {
	n := p.n
	P, Q, T := p.p.M, p.q.M, p.t.M
	H := 9
	V := new(big.Int).Exp(p.t.half, big.NewInt(15), nil)
	V = mulInt(V, 64, H, H, n, n, n, n, n, n, n, n, n)
	F := plusInt(mulInt(p.t.half, n, n, H), mulInt(P, 2*n+1, 21))
	check(mulInt(F, 2).Cmp(Q) < 0, "log phase bound")
	calls := 2 * (terms + 2)
	a := plusInt(mulInt(V, calls, n+n*n), big.NewInt(int64(n*H)))
	b := mulInt(times(V, F), calls, n, n)
	c := big.NewInt(int64(12 * (n + n*n)))
	den := times(times(P, Q), T)
	num := plusInt(plusInt(times(a, times(Q, T)), times(b, times(P, T))), times(c, times(P, Q)))
	return floorBits(num, den)
}
