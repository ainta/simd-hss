package main

// Fuse the last baby steps with expansion back to q. Their input was
// lifted already. Its value can be permuted at q without a new cut.
// The tag traverses q -> p -> q. Keep the two fresh translations in
// coefficient space and postpone the signed permutation to the end.
// This is valid because automorphisms preserve the ideal differences.
func (e *denseEvaluator) liftedBaby(x state, k edge, i int) state {
	q, p := e.q, e.p
	g := k.images[i]
	if g.ct.a == nil {
		// Only possible for the identity under the fixed key.
		y := state{q.copy(x.x), q.copy(x.tag)}
		e.save(q, k.id, y)
		return y
	}
	a := q.dot2(x, g.ct)
	q.inverse(a)
	q.translate(a, e.coins)
	u := e.qp.coeffs(a)
	q.put(a)
	p.translate(u, e.coins)
	t := e.pq.coeffs(u)
	p.put(u)
	q.forward(t)
	y := state{q.permute(x.x, g.idx), q.permute(t, g.idx)}
	q.put(t)
	e.DD++
	e.aut++
	e.inner++
	e.outer++
	e.save(q, k.id, y)
	return y
}
