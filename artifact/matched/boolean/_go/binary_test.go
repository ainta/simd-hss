package main

import "testing"

func TestAllLimbWidths(t *testing.T) {
	const n = 1024
	t0 := stream(seed{13, 10, 9})
	for width := 21; width <= 60; width++ {
		q := newBasis(n, primes(width, 3, 2*n), neg(n))
		for trial := 0; trial < 12; trial++ {
			x := state{q.uniform(t0), q.uniform(t0)}
			c := cipher{q.uniform(t0), q.uniform(t0)}
			for k, m := range q.mod {
				for bit, s := range []poly{x.x, x.tag, c.a, c.b} {
					values := q.limb(s, k)
					for j := 0; j < 16; j++ {
						values[j] = uint64((j>>bit)&1) * (m - 1)
					}
				}
			}
			exact(t, q.dot2(x, c), q.dot(x, c))
		}
	}
}
