package main

// A whole row can be accumulated before rounding. The vector kernel
// reduces just once per output coefficient, even when the row draws
// on several different input digits. No changes are made to ciphertexts.
type rowTerm struct{ x, tag, weight *uint64 }

// Use the same 2^104 Montgomery divisor as the CRT dot product.
// Multiplying the public weights by 2^40 preserves the regular 2^64
// representation of the input and output states.
func (M *matrix) prepareRows(b *basis) {
	if !hasIFMA {
		return
	}
	for _, f := range b.f {
		if f.m <= 1<<40 {
			return
		}
	}
	for _, row := range M.rows {
		if len(row) == 0 || len(row)*M.rowInputs() > 129 {
			return
		}
	}
	for _, row := range M.rows {
		for _, d := range row {
			for _, w := range d.weights {
				n := len(w) / len(b.f)
				check(n == b.n || (b.n/n >= 16 && b.n%n == 0), "matrix vector width")
				for k, f := range b.f {
					v := w[k*n : (k+1)*n]
					weightScale(v, f.m)
				}
			}
		}
	}
	M.wide = true
}

func (e *denseEvaluator) row(b *basis, M *matrix, row []diagonal, baby []state, digit int) state {
	n := b.n
	e.matrix += len(row) * M.rowInputs()
	if !M.wide {
		z := b.empty()
		for _, d := range row {
			for h := 0; h < M.rowInputs(); h++ {
				b.accWeight(z, baby[h*len(M.baby)+d.baby], d.weights[digit+h])
			}
		}
		return z
	}
	count := len(row) * M.rowInputs()
	check(count >= 1 && count <= 129 && n%16 == 0, "matrix row")
	z := state{b.take(), b.take()}
	var terms [129]rowTerm
	width := len(row[0].weights[0]) / len(b.f)
	step := n / width
	for k, f := range b.f {
		i := 0
		for _, d := range row {
			for h := 0; h < M.rowInputs(); h++ {
				x := baby[h*len(M.baby)+d.baby]
				w := d.weights[digit+h]
				terms[i] = rowTerm{&x.x[k*n], &x.tag[k*n], &w[k*width]}
				i++
			}
		}
		weightedRow(&z.x[k*n], &z.tag[k*n], terms[:count], n, step, f.m, -f.mr)
	}
	return z
}

// Forward H sums input digits in the public matrix. Reverse V
// receives a single polynomial after the preceding Horner step.
func (M *matrix) rowInputs() int {
	if M.inverse && !M.vertical {
		return M.in
	}
	return 1
}

// Reuse the same small working set across giant steps. Without tiling,
// a horizontal pass can stream the same baby states tens of times.
// Padding by one cache line prevents corresponding coefficients in
// different operands from all mapping to the same cache set.
func (e *denseEvaluator) rows(b *basis, M *matrix, baby []state) func(int, int) state {
	n := b.n
	if !M.wide || n < 2048 || len(baby) > 129 {
		return func(d, j int) state { return e.row(b, M, M.rows[j], baby, d) }
	}
	out := make([][]state, M.out)
	for d := range out {
		out[d] = make([]state, len(M.rows))
	}
	for d := range out {
		for j, row := range M.rows {
			out[d][j] = state{b.take(), b.take()}
			e.matrix += len(row) * M.rowInputs()
		}
	}
	width := len(M.rows[0][0].weights[0]) / len(b.f)
	period := n / width
	tile := 256
	if period != 1 {
		tile = min(tile, period)
	}
	check(n%tile == 0 && tile%16 == 0, "matrix tile")
	pitch := tile + 8
	tmp := make(poly, len(baby)*2*pitch)
	var terms [129]rowTerm
	for i := range baby {
		terms[i] = rowTerm{x: &tmp[2*i*pitch], tag: &tmp[(2*i+1)*pitch]}
	}
	digits := M.rowInputs()
	for k, f := range b.f {
		for start := 0; start < n; start += tile {
			off := k*n + start
			for i, x := range baby {
				dest := ((i%len(M.baby))*digits + (i / len(M.baby))) * 2 * pitch
				copy(tmp[dest:], x.x[off:off+tile])
				copy(tmp[dest+pitch:], x.tag[off:off+tile])
			}
			woff := k*width + start/period
			for d := range out {
				for j, row := range M.rows {
					idx := 0
					for _, diag := range row {
						for h := 0; h < digits; h++ {
							terms[idx].weight = &diag.weights[d+h][woff]
							idx++
						}
					}
					z := out[d][j]
					weightedRow(&z.x[off], &z.tag[off], terms[:idx], tile, period, f.m, -f.mr)
				}
			}
		}
	}
	return func(d, j int) state {
		z := out[d][j]
		out[d][j] = state{}
		return z
	}
}
