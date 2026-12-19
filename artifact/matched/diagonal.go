package main

import (
	"math"
	"math/big"
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// The (3,4) split profile. Smaller degrees reuse its primes to exercise
// all digit, rounding and key paths in the smoke tests.
const (
	r            = 3
	m            = 4
	firstBits    = 73
	lastBits     = 55
	bridgeBits   = 290
	bridgeDigits = 6
)

type order struct {
	n, b, c        int
	row, col, slot []int
}

func ordering(logN int) order {
	check(logN >= 8 && logN <= 16, "logN")
	n := 1 << logN
	h := order{n: n, b: 1 << ((logN + 1) / 2), c: 1 << (logN / 2), row: make([]int, n), col: make([]int, n), slot: make([]int, n)}
	seen := make([]bool, n)
	z := 1
	for j := 0; j < n/2; j++ {
		for _, g := range []int{z, 2*n - z} {
			i := g / 2
			h.row[i] = j / (h.c / 2)
			h.col[i] = i % h.c
			h.slot[i] = h.row[i] + h.b*h.col[i]
			check(!seen[h.slot[i]], "slot order")
			seen[h.slot[i]] = true
		}
		z = z * 5 % (2 * n)
	}
	return h
}

func negPerm(n, g int) []int {
	mask := 2*n - 1
	idx := make([]int, n)
	for i := 0; i < n; i++ {
		idx[reversed(i, n)] = reversed((((2*i+1)*g)&mask)/2, n)
	}
	return idx
}

func denseParams(n int) (t, p, q *basis) {
	const step = 2 << 16
	T := primes(55, 4, step)
	P := append(append([]uint64{}, T...), primes(59, 11, step)...)
	Q := primes(60, 29, step)
	return newBasis(n, T, neg(n)), newBasis(n, P, neg(n)), newBasis(n, Q, neg(n))
}

func (h order) encode(tq *baseChange, x ints) poly {
	t := tq.from
	z := t.take()
	for i, f := range t.f {
		v := t.limb(z, i)
		for j, s := range h.slot {
			v[reversed(j, t.n)] = f.mont(f.signed(x[s]))
		}
	}
	y := tq.lift(z, nil)
	t.put(z)
	return y
}

type shape struct {
	radixBits         int
	vertical, inverse bool
	digits, in, out   int
	baby, giant       []int
}

func makeShape(h order, vertical, inverse bool) shape {
	width := m
	if inverse {
		width = r
	}
	return makeShapeWidth(h, vertical, inverse, width)
}

func makeShapeWidth(h order, vertical, inverse bool, width int) shape {
	return shapeCosts(h, vertical, inverse, width, 1, 1)
}

// A baby step uses one outer cut, whereas a giant step can require
// two inner lifts. In the last pass the baby steps pay for those lifts
// and giant steps simply accumulate. Search these costs separately.
func shapeCosts(h order, vertical, inverse bool, width, babyCost, giantCost int) shape {
	n := h.n
	length, signs, step, origin := h.b, 1, h.c/2, 0
	if !vertical {
		length, signs, step, origin = h.c-1, 2, 1, n/2+1-h.c/2
	}
	a := shape{vertical: vertical, inverse: inverse, digits: width, in: 1, out: 1}
	a.radixBits = lastBits
	if inverse {
		a.radixBits = firstBits
	}
	if vertical == inverse {
		a.out = a.digits
	} else {
		a.in = a.digits
	}
	best, bs := int(^uint(0)>>1), 0
	for w := 1; w <= length; w++ {
		work := babyCost*w*a.in + giantCost*signs*((length+w-1)/w)*a.out
		dist := int(math.Abs(float64(w) - math.Round(math.Sqrt(float64(length*signs)))))
		score := (length*signs+1)*work + dist
		if score < best {
			best, bs = score, w
		}
	}
	g := func(x int) int { return int(pow(5, uint64(x), uint64(2*n))) }
	for j := 0; j < bs; j++ {
		a.baby = append(a.baby, g(step*j))
	}
	for j := 0; j < length; j += bs {
		v := g(origin + step*j)
		a.giant = append(a.giant, v)
		if !vertical {
			a.giant = append(a.giant, 2*n-v)
		}
	}
	return a
}

type diagonal struct {
	baby    int
	weights []poly
}
type matrix struct {
	shape
	rows [][]diagonal
	wide bool
}

// Pick a span of bits of |x|. big.Int.Bits is little-endian.
// The signed case uses truncation toward zero for every digit.
func wordWindow(z []big.Word, off, w int, out *[5]uint64) int {
	count := (w + 63) / 64
	for j := 0; j < count; j++ {
		i := off/64 + j
		var a uint64
		if i < len(z) {
			a = uint64(z[i]) >> (off % 64)
			if i+1 < len(z) {
				a |= uint64(z[i+1]) << (64 - off%64)
			}
		}
		if j == count-1 && w%64 != 0 {
			a &= uint64(1)<<(w%64) - 1
		}
		out[j] = a
	}
	for count > 0 && out[count-1] == 0 {
		count--
	}
	return count
}

func split(src, dst *basis, x poly, signed bool, w, count int) []poly {
	check(w > 0 && w <= 320 && src.n == dst.n && w*count >= src.M.BitLen()-boolInt(signed), "digit capacity")
	a := src.copy(x)
	src.inverse(a)
	z := make([]poly, count)
	for i := range z {
		z[i] = dst.take()
	}
	if len(src.mod) == 4 && signed && w <= 127 && bits.UintSize == 64 {
		split4(src, dst, a, w, z)
	} else {
		splitGeneral(src, dst, a, signed, w, z)
	}
	src.put(a)
	for _, v := range z {
		dst.forward(v)
	}
	return z
}

func splitGeneral(src, dst *basis, a poly, signed bool, w int, z []poly) {
	var tmp composer
	for j := 0; j < src.n; j++ {
		u := src.compose(a, j, signed, &tmp)
		words := u.Bits()
		for d, v := range z {
			var limbs [5]uint64
			n := wordWindow(words, w*d, w, &limbs)
			for k, m := range dst.mod {
				var y uint64
				for l := n - 1; l >= 0; l-- {
					_, y = bits.Div64(y, limbs[l], m)
				}
				if u.Sign() < 0 && y != 0 {
					y = m - y
				}
				v[k*src.n+j] = y
			}
		}
	}
}

func boolInt(ok bool) int {
	if ok {
		return 1
	}
	return 0
}

func makeMatrix(h order, s shape, t, dst *basis) *matrix {
	n, div := h.n, h.b
	width, limit, signs := n, h.b, 1
	a, b := t, dst
	if !s.vertical {
		width, limit, signs, div = h.c, h.c-1, 2, h.c
		small := func(z *basis) *basis {
			w := newBasis(h.c, z.mod, neg(h.c))
			for i, f := range z.f {
				check(pow(z.ft[i].(*negacyclic).root, uint64(h.b), f.m) == w.ft[i].(*negacyclic).root, "subfield root")
			}
			return w
		}
		a, b = small(t), small(dst)
	}
	// Diagonal entries refer to the natural root indices. The Lattigo NTT
	// stores them in bit-reversed order in each (sub)ring.
	roots := make([]poly, len(t.mod))
	for i, f := range t.f {
		w := make(poly, 2*n)
		w[0] = f.mont(1)
		if s.inverse {
			w[0] = f.mont(pow(uint64(div), f.m-2, f.m))
		}
		root := f.mont(t.ft[i].(*negacyclic).root)
		for j := 1; j < len(w); j++ {
			w[j] = f.mul(w[j-1], root)
		}
		roots[i] = w
	}
	z := &matrix{shape: s, rows: make([][]diagonal, len(s.giant))}
	ab := newChange(a, b)
	mask := 2*n - 1
	for j, G := range s.giant {
		back := int(pow(uint64(G), uint64(n-1), uint64(2*n)))
		for i, F := range s.baby {
			if (j/signs)*len(s.baby)+i >= limit {
				continue
			}
			diag := a.zero()
			for l := 0; l < width; l++ {
				u := (((2*l + 1) * back) & (2*width - 1)) >> 1
				v := (((2*u + 1) * ((F * G) & mask)) & mask) >> 1
				if !s.inverse {
					u, v = v, u
				}
				var exp int
				if s.vertical {
					if h.col[u] != h.col[v] {
						continue
					}
					exp = (2*v + 1) * h.row[u]
				} else {
					if h.row[u] != h.row[v] {
						continue
					}
					exp = (2*h.col[v] + 1) * h.b * h.col[u]
				}
				if s.inverse {
					exp = -exp
				}
				pos := reversed(l, width)
				for k, w := range roots {
					diag[k*width+pos] = w[exp&mask]
				}
			}
			var weights []poly
			if s.out > 1 {
				weights = split(a, b, diag, true, s.radixBits, s.out)
			} else if s.inverse {
				for d := 0; d < s.in; d++ {
					y := a.copy(diag)
					a.scale(y, a.scalars(new(big.Int).Lsh(big.NewInt(1), uint(firstBits*d))))
					weights = append(weights, ab.lift(y, nil))
					a.put(y)
				}
			} else {
				weights = []poly{ab.lift(diag, nil)}
			}
			a.put(diag)
			z.rows[j] = append(z.rows[j], diagonal{i, weights})
		}
	}
	return z
}

func (b *basis) accWeight(z, x state, w poly) {
	if len(w) == b.size() {
		b.acc(z.x, x.x, w)
		b.acc(z.tag, x.tag, w)
		return
	}
	c := len(w) / len(b.mod)
	step := b.n / c
	check(c*step == b.n, "subfield weights")
	for k, f := range b.f {
		y, t, u, v := b.limb(z.x, k), b.limb(z.tag, k), b.limb(x.x, k), b.limb(x.tag, k)
		for i, h := range w[c*k : c*(k+1)] {
			// A period-C vector in natural frequency order is constant
			// on blocks of length B after bit reversal.
			for j := i * step; j < (i+1)*step; j++ {
				y[j] = ring.CRed(y[j]+ring.MRed(u[j], h, f.m, f.mr), f.m)
				t[j] = ring.CRed(t[j]+ring.MRed(v[j], h, f.m, f.mr), f.m)
			}
		}
	}
}
