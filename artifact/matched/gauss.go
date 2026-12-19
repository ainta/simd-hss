package main

import (
	"encoding/binary"
	"math/big"
	"sort"
)

// One possible integer CDF for Kim's truncated Gaussian. Sigma = 3.2,
// |e| <= 64. 384 bits keep even the outermost mass nonzero. The benchmark
// specifies the table here because Kim does not specify a CDF precision.
var cdf = makeCDF()

func makeCDF() (z [64][6]uint64) {
	f := func() *big.Float { return new(big.Float).SetPrec(640) }
	// exp(-25/512) = exp(-1/(2*sigma^2)).
	factor := f().SetFloat64(-25.0 / 512.0)
	term := f().SetInt64(1)
	e := f().SetInt64(1)
	for i := 1; i <= 120; i++ {
		term.Mul(term, factor)
		term.Quo(term, f().SetInt64(int64(i)))
		e.Add(e, term)
	}
	total, weight := f().SetInt64(1), f().SetInt64(2)
	var sums [64]*big.Float
	for j := 1; j <= 64; j++ {
		sums[j-1] = f().Set(total)
		for a := 0; a < 2*j-1; a++ {
			weight.Mul(weight, e)
		}
		total.Add(total, weight)
	}
	for i, s := range sums {
		s.Quo(s, total)
		s.SetMantExp(s, 384)
		cut, _ := s.Int(nil)
		raw := cut.FillBytes(make([]byte, 48))
		for j := range z[i] {
			z[i][j] = binary.BigEndian.Uint64(raw[j*8:])
		}
	}
	return
}

func (t *tape) gaussian(n int) ints {
	a := make(ints, n)
	for i := range a {
		r := t.word()
		j := sort.Search(len(cdf), func(j int) bool { return cdf[j][0] >= r })
		if j < len(cdf) && cdf[j][0] == r {
			var tail [5]uint64
			for p := range tail {
				tail[p] = t.word()
			}
			for j < len(cdf) && cdf[j][0] == r {
				smaller := false
				for h, v := range tail {
					if v != cdf[j][h+1] {
						smaller = v < cdf[j][h+1]
						break
					}
				}
				if smaller {
					break
				}
				j++
			}
		}
		a[i] = int64(j)
		if j != 0 && t.word()&1 == 1 {
			a[i] = -a[i]
		}
	}
	return a
}
