package main

import (
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// Process one cache line of coefficients at a time. This is the same
// centered conversion as in crt.go. For limb-aligned large rings the
// column-by-column version repeatedly evicts its own input and output.
func (c *baseChange) tiles(x, y poly) {
	a, b := c.from, c.to
	n, L := a.n, len(a.f)
	mask := uint64(1)<<c.sh - 1
	var u [129][8]uint64
	var scratch composer
	// Each fixed-point multiply truncates the fraction by less than
	// 2^60 units of the last place. For L <= 128 the total error
	// in its high word is at most ceil(L/16), with no sum overflow.
	danger := uint64((L + 15) / 16)
	j := 0
	for ; j+8 <= n; j += 8 {
		var hi, lo [8]uint64
		for i, f := range a.f {
			src := (*[8]uint64)(x[i*n+j:])
			inv, frac := a.inv[i], c.frac[i]
			for h, v := range src {
				z := ring.MRed(v, inv, f.m, f.mr)
				u[i][h] = z
				hi[h], lo[h] = mac128(hi[h], lo[h], z, frac)
			}
		}
		var ambiguous uint
		for h, z := range hi {
			z += uint64(1) << (c.sh - 1)
			if z&mask > mask-danger {
				ambiguous |= 1 << h
			}
			u[L][h] = z >> c.sh
		}
		for k := 0; k < len(b.f); k++ {
			if hasIFMA && c.packed[k] != nil {
				dotFour(&u, &c.packed[k][0], &y[k*n+j], L+1, n)
				k += 3
				continue
			}
			f := b.f[k]
			dst := (*[8]uint64)(y[k*n+j:])
			if l := c.overlap[k]; l >= 0 {
				*dst = *(*[8]uint64)(x[l*n+j:])
				continue
			}
			if hasIFMA && c.wide[k] != nil {
				dotIFMA(dst, &u, c.wide[k], f.m, -f.mr)
				continue
			}
			// Four independent multiply-accumulate chains. H remains
			// below 8*m with 128 limbs and below 2*m with 32.
			for off := 0; off < 8; off += 4 {
				var H0, H1, H2, H3, L0, L1, L2, L3 uint64
				for i, w := range c.rows[k] {
					row := (*[4]uint64)(u[i][off:])
					H0, L0 = mac128(H0, L0, row[0], w)
					H1, L1 = mac128(H1, L1, row[1], w)
					H2, L2 = mac128(H2, L2, row[2], w)
					H3, L3 = mac128(H3, L3, row[3], w)
				}
				dst[off] = reduce128(H0, L0, f)
				dst[off+1] = reduce128(H1, L1, f)
				dst[off+2] = reduce128(H2, L2, f)
				dst[off+3] = reduce128(H3, L3, f)
				if L > 32 {
					for h := off; h < off+4; h++ {
						x := dst[h]
						for reps := 2; reps < 8; reps++ {
							x = ring.CRed(x, f.m)
						}
						dst[h] = x
					}
				}
			}
		}
		// If the floor of the fixed-point quotient was ambiguous, use
		// integer CRT for precisely those positions, including exact ties.
		for ambiguous != 0 {
			pos := j + bits.TrailingZeros(ambiguous)
			v := a.compose(x, pos, true, &scratch)
			for k, m := range b.mod {
				y[k*n+pos] = modU(v, m)
			}
			ambiguous &= ambiguous - 1
		}
	}
	// Non-power-of-two subrings can leave a short tail.
	for ; j < n; j++ {
		v := a.compose(x, j, true, &scratch)
		for k, m := range b.mod {
			y[k*n+j] = modU(v, m)
		}
	}
}

func mac128(h, l, x, y uint64) (uint64, uint64) {
	hi, lo := bits.Mul64(x, y)
	sum, carry := bits.Add64(l, lo, 0)
	h, _ = bits.Add64(h, hi, carry)
	return h, sum
}

func reduce128(h, l uint64, f field) uint64 {
	cut, _ := bits.Mul64(l*f.mr, f.m)
	return ring.CRed(ring.CRed(h+f.m-cut, f.m), f.m)
}
