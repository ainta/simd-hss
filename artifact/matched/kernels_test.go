package main

import (
	"math/big"
	"slices"
	"testing"
)

// Exercise all digit widths, including *non-power-of-two* group sizes.
func TestCRTGadget(t *testing.T) {
	const n = 256
	q := newBasis(n, primes(60, 29, 2*n), neg(n))
	tape := stream(seed{13})
	x := q.uniform(tape)
	for _, d := range []int{1, 3, 4, 5, 6, 8, 10, 15, 29} {
		sum := q.zero()
		for _, g := range makeGadget(q, d) {
			out := g.lift(x)
			y := g.project(out)
			q.add(sum, y)
			q.put(y)
			// Cross-check centered extension in coefficient space.
			q.inverse(out)
			b := g.extend.from
			u := b.copy(x[g.lo:g.hi])
			b.inverse(u)
			var s composer
			for i := 0; i < n; i += 17 {
				want := b.compose(u, i, true, &s)
				for j, m := range q.mod {
					if modU(want, m) != out[j*n+i] {
						t.Fatalf("centered CRT gadget with %d digits", d)
					}
				}
			}
			q.put(out)
		}
		exact(t, sum, x)
		q.put(sum)
	}
}

func TestIFMA(t *testing.T) {
	if !hasIFMA {
		t.Skip("CPU lacks AVX-512 IFMA or purego build")
	}
	tape := stream(seed{234})
	for _, width := range []int{31, 38, 44, 51, 52, 53, 55, 57, 59, 60} {
		m := primes(width, 1, 512)[0]
		f := newField(m)
		radix := power2(104)
		// Inputs need not be smaller than the destination modulus.
		for rows := 1; rows <= 129; rows++ {
			var src [129][8]uint64
			weights := make(poly, rows)
			for i := 0; i < rows; i++ {
				v := tape.word() % m
				if rows%2 == 0 {
					v = m - 1
				}
				weights[i] = modU(times(bigU(v), radix), m)
				src[i] = [8]uint64{0, 1, (1 << 52) - 1, 1 << 52, (1 << 60) - 1, tape.word() >> 4, tape.word() >> 4, tape.word() >> 4}
			}
			var got [8]uint64
			dotIFMA(&got, &src, weights, m, -f.mr)
			for k := 0; k < 8; k++ {
				sum := new(big.Int)
				for i, w := range weights {
					sum.Add(sum, times(bigU(src[i][k]), bigU(w)))
				}
				sum.Mul(sum, new(big.Int).ModInverse(radix, bigU(m)))
				if want := modU(sum, m); got[k] != want {
					t.Fatalf("w=%d rows=%d lane=%d got %d want %d", width, rows, k, got[k], want)
				}
			}
		}
	}
}

func TestFusedDot(t *testing.T) {
	n := 256
	q := newBasis(n, primes(60, 4, 2*n), neg(n))
	tape := stream(seed{114})
	x := state{q.uniform(tape), q.uniform(tape)}
	c := cipher{q.uniform(tape), q.uniform(tape)}
	exact(t, q.dot2(x, c), q.dot(x, c))
	for k, m := range q.mod {
		for _, a := range []poly{x.x, x.tag, c.a, c.b} {
			q.limb(a, k)[0] = m - 1
		}
	}
	exact(t, q.dot2(x, c), q.dot(x, c))
}

func TestWideCRT(t *testing.T) {
	// Reference logarithmic programs use much wider rings than the
	// fast two-pass implementation. Include a partial eight-lane tile.
	for _, size := range []int{33, 64, 127, 128} {
		n := 35
		from := newBasis(n, primes(60, size, 512), nil)
		to := newBasis(n, append(primes(59, 5, 512), from.mod[0]), nil)
		c := newChange(from, to)
		v := from.uniform(stream(seed{92, byte(size)}))
		for k, m := range from.mod {
			u := from.limb(v, k)
			u[0] = modU(from.half, m)
			u[1] = (u[0] + 1) % m
			// All CRT digits are at their maximum simultaneously.
			u[2] = m - modU(from.quot[k], m)
		}
		z := c.coeffs(v)
		var s composer
		for j := 0; j < n; j++ {
			x := from.compose(v, j, true, &s)
			for k, m := range to.mod {
				if z[k*n+j] != modU(x, m) {
					t.Fatalf("wide CRT mismatch at size %d index %d", size, j)
				}
			}
		}
	}
}

func TestIFMANTT(t *testing.T) {
	if !hasIFMA {
		t.Skip("no IFMA")
	}
	tape := stream(seed{1, 35, 87})
	for _, n := range []int{256, 512, 1024, 4096, 32768, 65536} {
		for _, width := range []int{28, 31, 42, 44, 51, 52, 53, 55, 58, 59, 60} {
			q := primes(width, 1, 2*n)[0]
			ref := neg(n)(newField(q)).(*negacyclic)
			fast := *ref
			if fast.fast == nil {
				t.Fatal("IFMA dispatch disabled")
			}
			ref.fast = nil
			for trial := 0; trial < 4; trial++ {
				x := make(poly, n)
				for j := range x {
					switch trial {
					case 0:
						x[j] = tape.word() % q
					case 1:
						x[j] = q - 1
					case 2:
						x[j] = uint64(j&1) * (q - 1)
					case 3:
						if j == n-1 {
							x[j] = q / 2
						}
					}
				}
				y := append(poly(nil), x...)
				ref.forward(x)
				fast.forward(y)
				if !slices.Equal(x, y) {
					t.Errorf("forward n=%d width=%d trial=%d", n, width, trial)
					exact(t, x, y)
				}
				ref.inverse(x)
				fast.inverse(y)
				if !slices.Equal(x, y) {
					t.Errorf("inverse n=%d width=%d trial=%d", n, width, trial)
					exact(t, x, y)
				}
			}
		}
	}
}

func BenchmarkNTT(b *testing.B) {
	const n = 65536
	a := newBasis(n, primes(60, 1, 2*n), neg(n))
	ref := *a.ft[0].(*negacyclic)
	ref.fast = nil
	for _, item := range []struct {
		name string
		ft   transform
	}{{"Lattigo", &ref}, {"Dispatch", a.ft[0]}} {
		x := a.uniform(stream(seed{39}))
		b.Run(item.name, func(t *testing.B) {
			for i := 0; i < t.N; i++ {
				item.ft.forward(x)
				item.ft.inverse(x)
			}
		})
	}
}

// Compare the tiled AVX-512 path with the scalar matrix implementation
// over all four passes, including the last partial giant block.
func TestTiledMatrix(t *testing.T) {
	if !hasIFMA {
		t.Skip("no IFMA")
	}
	h := ordering(11)
	rand := stream(seed{54, 129})
	mod := newBasis(h.n, primes(60, 3, 2*h.n), neg(h.n))
	aux := newBasis(h.n, primes(55, 4, 2*h.n), neg(h.n))
	e := new(denseEvaluator)
	for j := 0; j < 4; j++ {
		M := makeMatrix(h, makeShape(h, j == 0 || j == 3, j < 2), aux, mod)
		v := make([]state, len(M.baby)*M.rowInputs())
		for k := range v {
			v[k] = state{mod.uniform(rand), mod.uniform(rand)}
		}
		ref := make([]state, 0, M.out*len(M.rows))
		for d := 0; d < M.out; d++ {
			for _, row := range M.rows {
				ref = append(ref, e.row(mod, M, row, v, d))
			}
		}
		M.prepareRows(mod)
		if !M.wide {
			t.Fatal("matrix path disabled")
		}
		get := e.rows(mod, M, v)
		for d := 0; d < M.out; d++ {
			for i := range M.rows {
				z := get(d, i)
				w := ref[d*len(M.rows)+i]
				exact(t, z.x, w.x)
				exact(t, z.tag, w.tag)
			}
		}
	}
}

func TestIFMAMixed(t *testing.T) {
	if !hasIFMA {
		t.Skip("IFMA unavailable")
	}
	tape := stream(seed{131})
	for _, m := range []uint64{primes(54, 1, 2*81*25*49)[0], primes(54, 10, 2*512*243)[9]} {
		f := newField(m)
		for step := 8; step <= 55; step++ {
			for width := 2; width <= 7; width++ {
				const left = 2
				s := radixStep{width: width, step: step, left: left}
				tab := make(poly, left*width*width)
				v := make(poly, 2*width*left*step)
				for i := range v {
					v[i] = tape.word() % m
				}
				for i := range tab {
					tab[i] = tape.word() % m
				}
				for i := 0; i < width; i++ {
					v[i*left*step] = m - 1
					tab[i] = f.mont(m - 1)
				}
				ref := slices.Clone(v)
				s.apply(ref, tab, f)
				s.run(v, tab, radixWeights(tab, f), f)
				if !slices.Equal(v, ref) {
					t.Fatalf("mixed radix width=%d step=%d", width, step)
				}
			}
		}
	}
}
