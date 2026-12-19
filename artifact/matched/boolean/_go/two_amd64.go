//go:build !purego

package main

//go:noescape
func twoWide(dst, x, y, b, a *uint64, n int, m, negInv uint64)

//go:noescape
func twoSmall(dst, x, y, b, a *uint64, n int, m, negInv uint64)

// This conversion accepts the same two 2^64-Montgomery operands as the
// scalar implementation. There is no preconditioning of the ciphertext.
func (q *basis) vectorDot(x state, c cipher) poly {
	z := q.take()
	for i, f := range q.f {
		off := i * q.n
		fn := twoWide
		if f.m < 1<<52 {
			fn = twoSmall
		}
		fn(&z[off], &x.x[off], &x.tag[off], &c.b[off], &c.a[off], q.n, f.m, -f.mr)
	}
	return z
}
