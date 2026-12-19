package main

import (
	"os"
	"testing"
)

func TestDenseProfile(t *testing.T) {
	if testing.Short() || os.Getenv("HSS_PROFILE") != "yes" {
		t.Skip("manual profile")
	}
	aesShifts = true
	c := config{logN: 16, bits: 2, engine: "dense", product: true, target: 180, shared: true}
	p, err := makePlan(c)
	must(err)
	runProgram(p, c, true)
}
func BenchmarkCenteredCRT(b *testing.B) {
	n := 65536
	p := newBasis(n, primes(59, 14, 2*n), neg(n))
	q := newBasis(n, primes(60, 29, 2*n), neg(n))
	for _, x := range []struct {
		name     string
		from, to *basis
	}{{"pq", p, q}, {"qp", q, p}} {
		c := newChange(x.from, x.to)
		v := x.from.uniform(fresh())
		b.Run(x.name, func(t *testing.B) {
			for i := 0; i < t.N; i++ {
				x.to.put(c.coeffs(v))
			}
		})
	}
}
