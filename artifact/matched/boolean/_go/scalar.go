package main

import "fmt"

// The single-slot control uses Section 7.1's 161-bit modulus. Both
// operands are ordinary public-key BKS ciphertext pairs. The only
// plaintext coefficient is the constant term, including after Load.
func runScalar() {
	const n = 8192
	start := cpu()
	P := primes(37, 2, 2*n)
	D := append(primes(43, 1, 2*n), primes(44, 1, 2*n)...)
	q := newBasis(n, append(P, D...), neg(n))
	p, d := newBasis(n, P, nil), newBasis(n, D, nil)
	v := &tensorProgram{q: q, p: p, d: d, gains: q.scalars(d.M), round: newRound(q, p, d), addr: []int{0}}
	constants := cpu() - start
	var val validator
	start = cpu()
	t := fresh()
	sk, _ := v.commonKeys(&val, t)
	units := q.unit(sk, t)
	keys := cpu() - start
	x, y := bitVector(1, t), bitVector(1, t)
	z := ints{x[0] * y[0]}
	start = cpu()
	cx, cy := v.encrypt(x), v.encrypt(y)
	enc := cpu() - start
	printHeader("bks", n, 1, nil, p, q, constants, keys, enc, v.publicPairs, 2)
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := range res {
		e := tensorEvaluator{tensorProgram: v, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, v.encode(y), v.encode(z))
		res[i] = scalarServer(&e, i, units[i], cx, cy)
		res[i].report(i)
		fmt.Printf("rounding server=%d extra_shifts=%d\n", i, e.exceptional)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, 1)
}

func scalarServer(e *tensorEvaluator, i int, one state, cx, cy input) result {
	start := cpu()
	var y, z state
	var out result
	out.load = e.measure(func() { y = e.base(one, cy) })
	e.saveValue(e.q, y)
	out.mult = e.measure(func() { z = e.base(y, cx) })
	e.saveValue(e.q, z)
	e.q.drop(y)
	now := cpu()
	out.output = e.q.output(z.x, i, e.addr, e.releaseCoins())
	out.release = cpu() - now
	e.q.drop(z)
	out.audit, out.total = e.audit, cpu()-start
	check(out.mult.aut == 0 && out.mult.DD == 2 && out.load.DD == 2, "BKS")
	return out
}
