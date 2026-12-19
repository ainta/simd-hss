package main

// In the compact wire format a client sends one encryption under an
// input key. The evaluator expands it with a CRT bridge. In the direct
// format the client constructs both ciphertexts under the source key.
// The second uses a public encryption of the *next* tag key. Its phase
// is s'W + p(e_Z + W e_link), with no encryption of a function of s.
func (r *residueProgram) issue(x ints) []input {
	a := r.common
	out := make([]input, len(r.parts))
	if !a.direct {
		for i, v := range r.encrypt(x) {
			out[i].value = v
		}
		return out
	}
	q := a.q
	rng := fresh()
	for i, s := range r.parts {
		w := s.h.encode(s.tq, x)
		z := q.encryptZero(a.pk, rng, rng.binomial, a.ps)
		v := q.encryptZero(a.pk, rng, rng.binomial, a.ps)
		q.add(z.b, w)
		q.acc(v.b, w, a.link.b)
		q.acc(v.a, w, a.link.a)
		q.put(w)
		out[i] = input{z, v}
	}
	return out
}

func (a *denseProgram) literal(one bool) input {
	q := a.q
	if one {
		v := input{value: cipher{q.scalar(bigU(1)), q.zero()}}
		if a.direct {
			v.tag = cipher{q.copy(a.link.b), q.copy(a.link.a)}
		}
		return v
	}
	v := input{value: cipher{q.zero(), q.zero()}}
	if a.direct {
		v.tag = cipher{q.zero(), q.zero()}
	}
	return v
}
func (q *basis) copyInput(w input) input {
	a := input{value: cipher{q.copy(w.value.b), q.copy(w.value.a)}}
	if w.tag.a != nil {
		a.tag = cipher{q.copy(w.tag.b), q.copy(w.tag.a)}
	}
	return a
}
func (q *basis) subInput(x, y input) {
	q.sub(x.value.a, y.value.a)
	q.sub(x.value.b, y.value.b)
	if x.tag.a != nil {
		q.sub(x.tag.a, y.tag.a)
		q.sub(x.tag.b, y.tag.b)
	}
}
func (q *basis) dropInput(w input) {
	q.put(w.value.a)
	q.put(w.value.b)
	if w.tag.a != nil {
		q.put(w.tag.a)
		q.put(w.tag.b)
	}
}

func (e *denseEvaluator) ready(k bridge, c input) input {
	if c.tag.a != nil {
		return c
	}
	start := cpu()
	z := e.prepare(k, c.value)
	e.prepared += 3 * len(k.u)
	e.prep += cpu() - start
	return z
}

// A direct input is borrowed from the caller and may still be read
// by the other server. A bridge expansion belongs to its evaluator.
func (e *denseEvaluator) discard(w input) {
	if !e.direct {
		e.q.dropInput(w)
	}
}
