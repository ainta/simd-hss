package main

// A digit uses a disjoint range of ciphertext RNS primes. The corresponding
// gadget element is the CRT idempotent (one on that range, zero elsewhere).
// Thus sum_j G_j * center(x mod Q_j) = x mod q. No large integer composition
// or division is needed on the input path.
type crtDigit struct {
	lo, hi int
	extend *baseChange
}

func makeGadget(q *basis, count int) []crtDigit {
	check(count > 0 && count <= len(q.mod), "CRT digit count")
	parts := make([]crtDigit, count)
	for j := range parts {
		lo, hi := j*len(q.mod)/count, (j+1)*len(q.mod)/count
		s := newBasis(q.n, q.mod[lo:hi], nil)
		s.ft = q.ft[lo:hi]
		parts[j] = crtDigit{lo * q.n, hi * q.n, newChange(s, q)}
	}
	return parts
}

// Multiply by a CRT idempotent in the evaluation basis.
func (d crtDigit) project(x poly) poly {
	z := d.extend.to.zero()
	copy(z[d.lo:d.hi], x[d.lo:d.hi])
	return z
}

// The residues already present in x are also the NTT of this digit
// on its own limbs. Extend only the remaining limbs to the new domain.
func (d crtDigit) lift(x poly) poly {
	s, q := d.extend.from, d.extend.to
	v := s.copy(x[d.lo:d.hi])
	s.inverse(v)
	y := d.extend.coeffs(v)
	s.put(v)
	copy(y[d.lo:d.hi], x[d.lo:d.hi])
	for j, t := range q.ft {
		if off := j * q.n; off < d.lo || off >= d.hi {
			t.forward(q.limb(y, j))
		}
	}
	return y
}

// A bridge used by only one input level can set the input owner key z
// equal to the *destination* key s'. Then U_j = V_j, and the other
// message is G_j s'^2. Both refer only to a later vertex. Give the
// client one separate encryption of zero under s' for this level.
func (k *keyStream) crtBridge(sp poly, id int) bridge {
	a, q := k.a, k.a.q
	owner := k.owner
	if a.perLevel {
		owner = sp
	}
	prod := q.mul(owner, sp)
	b := bridge{id: id, gadget: a.gadget}
	for _, g := range a.gadget {
		enc := func(x poly) cipher {
			msg := g.project(x)
			c := k.enc(msg, a.ps)
			q.put(msg)
			return c
		}
		b.u = append(b.u, enc(owner))
		if !a.perLevel {
			b.v = append(b.v, enc(sp))
		}
		b.w = append(b.w, enc(prod))
	}
	if a.perLevel {
		b.v = b.u
	}
	q.put(prod)
	k.advance(sp)
	if a.perLevel {
		a.pk = k.enc(nil, a.ps)
	}
	return b
}

// Stream the digits in pairs. At most two temporary R_q elements are
// live, even when the correctness calculation calls for many digits.
func (a *denseProgram) prepareCRT(k bridge, c cipher) input {
	q := a.q
	z := input{cipher{q.copy(c.b), q.zero()}, cipher{q.zero(), q.zero()}}
	add := func(y cipher, f poly, d cipher) { q.acc(y.b, f, d.b); q.acc(y.a, f, d.a) }
	for i, g := range k.gadget {
		x, y := g.lift(c.a), g.lift(c.b)
		add(z.value, x, k.u[i])
		add(z.tag, y, k.v[i])
		add(z.tag, x, k.w[i])
		q.put(x)
		q.put(y)
	}
	return z
}
