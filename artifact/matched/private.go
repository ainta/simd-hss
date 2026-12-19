package main

// Compare two separately encrypted words. An X layer makes one candidate
// for each possible Y digit. The Y layer selects the candidate privately.
// A single pair of linear transforms serves the whole block. No branch
// returns to the client or opens the carry between digits.

// For small widths test every pair. At larger widths use independent words
// with a few designated lanes for equalities, strict inequalities and ties
// in the high digits. Every lane participates in the encrypted computation.
func privateExamples(c config) ([]uint64, []uint64) {
	n := 1 << c.logN
	m := uint64(1)<<c.bits - 1
	x, y := make([]uint64, n), make([]uint64, n)
	tx, ty := fresh(), fresh()
	for i := range x {
		if 2*c.bits <= c.logN {
			x[i], y[i] = uint64(i)&m, (uint64(i)>>c.bits)&m
		} else {
			x[i], y[i] = tx.word()&m, ty.word()&m
		}
	}
	if 2*c.bits > c.logN {
		mid := (m >> 1) + 1
		copy(x, []uint64{0, m, 0, m, m - 1, m, mid, mid - 1})
		copy(y, []uint64{0, m, m, 0, m, m - 1, mid - 1, mid})
	}
	return x, y
}

// The X client sends L_k = [x < k], k = 1,...,r-1. The Y client sends
// [y = k]. At the first digit V_0 is identically zero and can be omitted.
// Each call reads only one private vector and public layout information.
func (r *residueProgram) encryptDigit(x []uint64, d window, isX bool) comparisons {
	first := boolInt(isX || d.shift == 0)
	result := make(comparisons, int(d.limit)+1-first)
	v := make(ints, len(x))
	for j := range result {
		k := uint64(j + first)
		for i, t := range x {
			a := t >> d.shift & d.limit
			if isX {
				v[i] = int64(boolInt(a < k))
			} else {
				v[i] = int64(boolInt(a == k))
			}
		}
		result[j] = r.issue(v)
	}
	return result
}

// V_k=(1-b)L_k+b L_{k+1} for k=0,...,r-1. L_0=0 and L_r=1.
// Each prepared ciphertext is used twice, with the same lifted left
// operands in every row. The unit at k=r is public and sent at no cost.
func (r *residueProgram) candidates(e *denseEvaluator, previous memory, raw comparisons, unit state, l level, pre, first bool) []memory {
	p, q := r.common.p, r.common.q
	out := make([]memory, len(raw)+boolInt(!first))
	for i := range out {
		out[i] = make(memory, len(r.parts))
	}
	for h, part := range r.parts {
		e.denseProgram = part
		var b, complement state
		if first {
			complement = e.lift(previous[0])
		} else {
			var carry state
			if pre {
				carry = e.combine(e.expand(previous[0], e.maps[0], l.maps[0]), l.maps[1])
			} else {
				carry = previous[h]
			}
			b = e.lift(carry)
			z := state{p.copy(unit.x), p.copy(unit.tag)}
			p.sub(z.x, carry.x)
			p.sub(z.tag, carry.tag)
			if pre {
				p.drop(carry)
			}
			complement = e.takeState(e.pq, z)
			e.inner += 2
		}
		var last input
		for k := range out {
			var w input
			if k < len(raw) {
				w = e.ready(l.input, raw[k][h])
			} else {
				one := r.common.literal(true)
				w = e.ready(l.input, one)
				if e.direct {
					defer q.dropInput(one)
				} else {
					q.dropInput(one)
				}
			}
			var z state
			switch {
			case first:
				z = state{e.dec(complement, w.value), e.dec(complement, w.tag)}
				e.discard(w)
			case k == 0:
				z = state{e.dec(b, w.value), e.dec(b, w.tag)}
				last = w
			default:
				z = state{e.sumDec(complement, last.value, b, w.value), e.sumDec(complement, last.tag, b, w.tag)}
				e.discard(last)
				last = w
			}
			e.save(p, l.input.id, z)
			out[k][h] = z
		}
		q.drop(complement)
		if !first {
			q.drop(b)
			e.discard(last)
		}
	}
	e.denseProgram = r.common
	return out
}

// V_y = sum_k V_k [y=k]. Sum in R_q before the two outer cuts, then
// perform the inverse transform just once if the block ends here.
func (r *residueProgram) selectCandidate(e *denseEvaluator, rows []memory, raw comparisons, l level, post bool) memory {
	check(len(rows) == len(raw), "private digit arity")
	q, p := r.common.q, r.common.p
	return r.mapBranches(e, l.maps[3].giant.id, post, func(h int) state {
		sum := q.empty()
		for k, row := range rows {
			w := e.ready(l.input, raw[k][h])
			a := e.lift(row[h])
			v := state{q.dot2(a, w.value), q.dot2(a, w.tag)}
			e.DD += 2
			q.plus(sum, v)
			q.drop(v)
			q.drop(a)
			e.discard(w)
		}
		z := e.takeState(e.qp, sum)
		e.outer += 2
		e.save(p, l.input.id, z)
		if !post {
			return z
		}
		ch := e.expand(z, e.maps[2], l.maps[2])
		p.drop(z)
		return e.finish(ch, l.maps[3])
	})
}

func (r *residueProgram) checkCandidates(rows [2][]memory, keys *keyStream, x []uint64, old ints, d window) {
	expected := make(ints, len(x))
	for k, row := range rows[0] {
		t := uint64(k + boolInt(d.shift == 0))
		for i, v := range x {
			a := v >> d.shift & d.limit
			expected[i] = int64(boolInt(a < t || (a == t && old[i] == 1)))
		}
		r.verifyBoundary([2]memory{row, rows[1][k]}, keys.current(), expected, true)
	}
}
