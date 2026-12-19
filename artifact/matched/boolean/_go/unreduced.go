package main

import (
	"fmt"
	"strconv"

	"github.com/tuneinsight/lattigo/v6/ring"
	"golang.org/x/sys/unix"
)

// This prime splits at every power-of-two dimension in the Boolean
// comparison. All rows release shares in the same field.
const binaryOutput = 1179649

func shareMod() uint64 {
	if binaryKernels {
		return binaryOutput
	}
	return 257
}

// Baseline for a degree fixed at setup. Work in BKS throughout the
// computation, with no coefficient restoration. The first limb divides
// p, so a final share is already an evaluation vector in the output field.
func rawCRT(args []string) {
	check(len(args) == 4, "binary crt logN degree extraPLimbs deltaLimbs")
	var cfg [4]int
	for j, u := range args {
		v, err := strconv.Atoi(u)
		must(err)
		cfg[j] = v
	}
	lg, d, a, b := cfg[0], cfg[1], cfg[2], cfg[3]
	check(lg >= 12 && lg <= 16 && d >= 2 && d <= 32 && a > 0 && b > 0, "CRT size")
	n := 1 << lg
	start := cpu()
	primes60 := primes(60, a+b, 2*n)
	P, D := append([]uint64{binaryOutput}, primes60[:a]...), primes60[a:]
	q, p, delta := newBasis(n, append(P, D...), neg(n)), newBasis(n, P, nil), newBasis(n, D, nil)
	v := &tensorProgram{q: q, p: p, d: delta, gains: q.scalars(delta.M), round: newRound(q, p, delta)}
	encoded := newBasis(n, []uint64{binaryOutput}, neg(n))
	constants := cpu() - start
	var val validator
	start = cpu()
	rng := fresh()
	sk, _ := v.commonKeys(&val, rng)
	units := q.unit(sk, rng)
	keys := cpu() - start
	key := randomKey()
	var role [2]tensorEvaluator
	for i := range role {
		role[i] = tensorEvaluator{tensorProgram: v, coins: shifts(key)}
	}
	y := units
	var reference poly
	want := make(ints, n)
	wall := cpu()
	var checked, ones int
	var client float64
	var totals, releases [2]float64
	for j := 0; j < d; j++ {
		bits := bitVector(n, rng)
		for k, x := range bits {
			if j == 0 {
				want[k] = x
			} else {
				want[k] *= x
			}
		}
		start = cpu()
		z := encoded.embedBits(bits)
		ct := v.encryptPolynomial(z)
		client += (cpu() - start).Seconds()
		direct := q.embed(z)
		if j == 0 {
			reference = direct
		} else {
			next := q.mul(reference, direct)
			q.put(direct)
			q.put(reference)
			reference = next
		}
		var audit vectorCheck
		var out [2]poly
		for i := range role {
			e := &role[i]
			e.tag = val.observe(i)
			e.vector = audit.observePoly(i, []poly{reference})
			old := y[i]
			c := e.measure(func() { y[i] = e.base(old, ct) })
			totals[i] += c.run.Seconds()
			check(c.DD == 2 && c.aut == 0, "CRT base product")
			e.saveValue(q, y[i])
			q.drop(old)
			fmt.Printf("step=%d server=%d forward=false reset=false dd=2 switches=0 outer=2 public_components=0 eval_s=%.9f\n", j+1, i, c.run.Seconds())
			if j != 0 {
				begin := cpu()
				out[i] = encoded.releaseBits(y[i].x[:n], i, e.coins)
				elapsed := (cpu() - begin).Seconds()
				releases[i] += elapsed
				fmt.Printf("release number=%d server=%d time_s=%.9f\n", j, i, elapsed)
			}
		}
		check(audit.seen == 1, "CRT coefficient audit")
		checked++
		if j > 0 {
			ones = 0
			for k, v := range want {
				check((out[0][k]+out[1][k])%binaryOutput == uint64(v), "raw CRT output")
				ones += int(v)
			}
		}
		q.dropInput(ct)
	}
	check(val.seen == d && len(val.saved) == d, "CRT tags")
	var usage unix.Rusage
	must(unix.Getrusage(unix.RUSAGE_SELF, &usage))
	fmt.Printf("config scheme=crt n=%d slots=%d degree=%d p=%d q=%d limbs=%d\n", n, n, d, p.M.BitLen(), q.M.BitLen(), len(q.mod))
	fmt.Println("primes p=", P, "q=", q.mod)
	fmt.Printf("SETUP constants_s=%.9f keygen_s=%.9f encrypt_all_s=%.9f public_pairs=1 pairs_per_input=2\n", constants.Seconds(), keys.Seconds(), client)
	for i := range totals {
		fmt.Printf("server id=%d evaluation_s=%.9f release_s=%.9f\n", i, totals[i], releases[i])
	}
	fmt.Printf("memory overall_s=%.9f peak_kib=%d\n", (cpu() - wall).Seconds(), usage.Maxrss)
	fmt.Printf("verified slots=%d ones=%d internal_tags=%d boundaries=%d modulus=%d ok=1\n", n, ones, val.seen, checked, binaryOutput)
}

func (b *basis) embedBits(x ints) ints {
	f := b.f[0]
	z := b.take()
	for j, v := range x {
		z[j] = f.mont(uint64(v))
	}
	b.inverse(z)
	y := make(ints, b.n)
	for j, v := range z {
		y[j] = int64(v)
		if v > f.m/2 {
			y[j] -= int64(f.m)
		}
	}
	b.put(z)
	return y
}

func (b *basis) releaseBits(x poly, server int, rng *tape) poly {
	z := b.uniform(rng)
	f := b.f[0]
	for j, v := range x {
		w := ring.CRed(v+z[j], f.m)
		if server == 0 {
			w = ring.CRed(f.m-w, f.m)
		}
		z[j] = ring.IMForm(w, f.m, f.mr)
	}
	return z
}
