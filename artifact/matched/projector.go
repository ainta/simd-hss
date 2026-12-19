package main

// Only one axis changes at a time. The projector weights therefore live
// in a single factor. Store the n_i active frequencies for each limb.
func addPower(v ints, a axis, j int, c int64) {
	j = (j%a.m + a.m) % a.m
	if j < a.n {
		v[j*a.stride] += c
		return
	}
	for k := j - a.n; k < a.n; k += a.h {
		v[k*a.stride] -= c
	}
}

type weight struct {
	baby  int
	coeff ints
	data  poly
	wide  poly
}
type projector struct {
	axis   axis
	blocks [][]weight
	count  int
	tile   int
}

// Kim (2026/1569), (15)-(18). For t = r h + k, the conductor-cleared
// trace dual is X^(-t)(1-X^((r+1)h)). Pre-rotate by the inverse giant.
func makeProjector(a axis, b *basis) projector {
	check(a.n%a.baby == 0, "rectangular BSGS")
	z := projector{axis: a, blocks: make([][]weight, a.n/a.baby)}
	local := a
	local.stride = 1
	var sub *basis
	if b != nil {
		sub = newBasis(a.n, b.mod, tensor([]axis{local}))
	}
	for i := 0; i < a.n; i++ {
		g := a.power(i)
		j, r := i/a.baby, i%a.baby
		back := a.power(-j * a.baby)
		v := make(ints, a.n)
		for _, u := range a.support {
			t := 2 * u
			check(t < a.n, "support")
			e := (1 - g) * t
			addPower(v, local, back*e, 1)
			addPower(v, local, back*(e+g*(t/a.h+1)*a.h), -1)
		}
		any := false
		for _, x := range v {
			any = any || x != 0
		}
		if !any {
			continue
		}
		w := weight{baby: r, coeff: v}
		if sub != nil {
			w.data = sub.embed(v)
		}
		z.blocks[j] = append(z.blocks[j], w)
		z.count++
	}
	return z
}

// Duplicate at most one vector-aligned period of the public diagonal.
// The first two factors repeat every 54 and 1080 positions. Reusing
// this tile avoids expanding their weights to the entire tensor.
func (p *projector) prepare(q *basis) {
	if !hasIFMA || q.n%16 != 0 {
		return
	}
	a := p.axis
	w := a.n * a.stride
	for w%16 != 0 {
		w *= 2
	}
	if q.n%w != 0 {
		return
	}
	p.tile = w
	for _, row := range p.blocks {
		for j := range row {
			v := &row[j]
			v.wide = make(poly, w*len(q.mod))
			for k, m := range q.mod {
				u := v.wide[k*w : (k+1)*w]
				for h := 0; h < len(u); h += a.stride {
					c := v.data[k*a.n+(h/a.stride)%a.n]
					for l := h; l < h+a.stride; l++ {
						u[l] = c
					}
				}
				weightScale(u, m)
			}
		}
	}
}

func (e *tensorEvaluator) applyProjectorRow(z projector, row []weight, baby []state) state {
	q := e.q
	if z.tile == 0 || len(row) == 0 {
		v := q.empty()
		for _, w := range row {
			e.accAxis(v, baby[w.baby], w.data, z.axis)
		}
		return v
	}
	out := state{q.take(), q.take()}
	terms := make([]rowTerm, len(row))
	for k, f := range q.f {
		for off := 0; off < q.n; off += z.tile {
			i := q.n*k + off
			for j, w := range row {
				u := baby[w.baby]
				terms[j] = rowTerm{&u.x[i], &u.tag[i], &w.wide[k*z.tile]}
			}
			weightedRow(&out.x[i], &out.tag[i], terms, z.tile, 1, f.m, -f.mr)
		}
	}
	e.matrix += len(row)
	return out
}

func (p projector) checkBasis() {
	a := p.axis
	a.stride = 1
	for i := 0; i < a.n; i++ {
		v := make(ints, a.n)
		for j, block := range p.blocks {
			g := a.power(j * a.baby)
			for _, w := range block {
				for h, x := range w.coeff {
					if x != 0 {
						addPower(v, a, (a.power(w.baby)*i+h)*g, x)
					}
				}
			}
		}
		for _, u := range a.support {
			if 2*u == i {
				v[i] -= int64(a.m)
			}
		}
		for _, x := range v {
			check(x == 0, "projector power basis")
		}
	}
}

func address(axes []axis, doubled bool) []int {
	at := []int{0}
	for _, a := range axes {
		var next []int
		for _, u := range a.support {
			off := u * a.stride
			if doubled {
				off *= 2
			}
			for _, i := range at {
				next = append(next, i+off)
			}
		}
		at = next
	}
	return at
}
