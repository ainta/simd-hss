package main

// A d-bit digit has public thresholds 1,...,2^d-1. The client encrypts
// g_j=[digit >= j] for *all* of them, before learning the comparison
// threshold. For d=1 this is just the original bit.
type window struct {
	shift, width     int
	limit, threshold uint64
}

func (c config) steps() int {
	if c.product {
		return 2 + boolInt(c.again)
	}
	return (1 + boolInt(c.private)) * ((c.bits + c.window - 1) / c.window)
}
func (c config) digit(i int) window {
	if c.product {
		return window{shift: i, width: 1, limit: 1}
	}
	pos := (i / (1 + boolInt(c.private))) * c.window
	width := min(c.bits-pos, c.window)
	m := uint64(1)<<width - 1
	return window{pos, width, m, c.threshold >> pos & m}
}
func (w window) high() bool  { return w.shift > 0 && w.threshold == w.limit }
func (w window) extra() bool { return w.shift > 0 && w.threshold > 0 && w.threshold < w.limit }
func (c config) counts() (inputs, extra int) {
	for i := 0; i < c.steps(); i++ {
		w := c.digit(i)
		inputs += int(w.limit)
		if c.private && i%2 == 1 && i > 1 {
			inputs++
		}
		extra += boolInt(w.extra())
	}
	return
}

// One base product makes two decryptions. Several products may share
// preparation of the same ciphertext or one cut on their sum.
func (c config) work(i int) (products, prepared, outputs int) {
	d := c.digit(i)
	if !c.private {
		count := 1 + boolInt(d.extra())
		return count, count, 1
	}
	r := int(d.limit) + 1
	if i == 0 {
		return r - 1, r - 1, r - 1
	}
	if i%2 == 0 {
		return 2*r - 1, r, r
	}
	k := r - boolInt(i == 1)
	return k, k, 1
}

type comparisons [][]input

func (a comparisons) release(q *basis) {
	for _, v := range a {
		for _, x := range v {
			q.dropInput(x)
		}
	}
}

func (r *residueProgram) encryptWindow(x []uint64, w window) comparisons {
	all := make(comparisons, w.limit)
	v := make(ints, len(x))
	for j := range all {
		for i, raw := range x {
			v[i] = int64(boolInt((raw >> w.shift & w.limit) > uint64(j)))
		}
		all[j] = r.issue(v)
	}
	return all
}

// A public query selects two adjacent encrypted prefixes. The previous
// result is b. The updated comparison is (g_t-g_{t+1}) b + (1-g_t).
// The boundary cases use b*(1-g_1) and 1+(b-1)*g_max. On the first
// digit the initial b is zero, so load 1-g_t directly. Return owned
// ciphertexts so no query changes the encrypted input.
func (r *residueProgram) query(a comparisons, w window) (factor, offset []input) {
	q := r.common.q
	factor = make([]input, len(r.parts))
	if w.extra() {
		offset = make([]input, len(r.parts))
	}
	for j := range factor {
		less := func(k uint64) input {
			if k == 0 {
				return r.common.literal(false)
			}
			z := r.common.literal(true)
			u := a[k-1][j]
			q.subInput(z, u)
			return z
		}
		switch {
		case w.shift == 0:
			factor[j] = less(w.threshold)
		case w.threshold == 0:
			factor[j] = less(1)
		default:
			x := a[w.threshold-1][j]
			z := q.copyInput(x)
			if w.extra() {
				y := a[w.threshold][j]
				q.subInput(z, y)
				offset[j] = less(w.threshold)
			}
			factor[j] = z
		}
	}
	return
}

// Fuse the two numerators of a digit update before the outer cut.
// This still accounts for both base products and both inner lifts.
func (e *denseEvaluator) sumDec(x state, c cipher, u state, d cipher) poly {
	a, b := e.q.dot2(x, c), e.q.dot2(u, d)
	e.q.add(a, b)
	e.q.put(b)
	z := e.consume(e.qp, a)
	e.DD += 2
	e.outer++
	return z
}
