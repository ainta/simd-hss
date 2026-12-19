package main

import (
	"fmt"
	"math/bits"
	"strings"
)

// A client holding a whole vector can encode either side of the Interval
// product in one plaintext before public encryption. The scalar-input
// controls remain in the separate signed-workload archive.
func (a *intervalProgram) encryptedBits(x ints, stride int) input {
	q, t := a.q, fresh()
	encZero := func() cipher {
		u := q.embed(a.sparse(t))
		z := cipher{q.embed(t.gaussian(q.n)), q.embed(t.gaussian(q.n))}
		q.acc(z.b, u, a.pk.b)
		q.acc(z.a, u, a.pk.a)
		q.put(u)
		return z
	}
	z := input{value: encZero(), tag: encZero()}
	w := make(ints, q.n)
	for j, v := range x {
		w[j*stride] = v
	}
	g := q.embed(w)
	q.scale(g, a.gains)
	q.add(z.value.b, g)
	q.add(z.tag.a, g)
	q.put(g)
	return z
}

// Same coefficient clearance as intervalProgram.multiply after packing.
// The client has prepared the multiplier and both servers borrow it.
func (a *intervalProgram) multiplyBits(e *tensorEvaluator, x state, c input) state {
	q := a.q
	v := e.base(x, c)
	for _, k := range a.rotations {
		y := e.rotate(v, k)
		q.plus(v, y)
		q.drop(y)
	}
	q.scale(v.x, a.normalize)
	q.scale(v.tag, a.normalize)
	e.scalar++
	y := state{q.copy(v.x), e.decrypt(v, a.ca)}
	q.drop(v)
	e.refresh(y)
	e.aut++
	e.save(q, 1, y)
	z := state{a.convert(y.x), a.convert(y.tag)}
	e.refresh(z)
	e.save(q, 0, z)
	return z
}

func (a *intervalProgram) bitServer(e *tensorEvaluator, i int, unit state, cx, cy input) result {
	start := cpu()
	var y, z state
	var out result
	out.load = e.measure(func() { y = e.base(unit, cy) })
	e.saveValue(a.q, y)
	out.mult = e.measure(func() { z = a.multiplyBits(e, y, cx) })
	e.saveValue(a.q, z)
	a.q.drop(y)
	now := cpu()
	out.output = a.q.output(z.x, i, a.addr, e.releaseCoins())
	out.release = cpu() - now
	a.q.drop(z)
	out.audit, out.total = e.audit, cpu()-start
	check(out.load.DD == 2 && out.mult.DD == bits.Len(uint(a.slots))+2 && out.mult.aut == out.mult.DD-2, "assigned interval")
	return out
}

func runIntervalBits(name string) {
	n, t := 8192, 32
	if strings.Contains(name, "64") {
		n, t = 16384, 64
	}
	var P, D []uint64
	switch name {
	case "interval-32", "interval-64":
		P = primes(42, 2, 2*n)
		D = append(primes(45, 1, 2*n), primes(46, 1, 2*n)...)
	case "interval-32-wide":
		P = primes(43, 2, 2*n)
		D = append(primes(44, 1, 2*n), primes(45, 1, 2*n)...)
	case "interval-64-wide":
		P = primes(45, 2, 2*n)
		D = primes(46, 2, 2*n)
	case "interval-32-bounded":
		P = primes(44, 2, 2*n)
		D = primes(50, 2, 2*n)
	case "interval-64-bounded":
		P = primes(47, 2, 2*n)
		D = primes(51, 2, 2*n)
	default:
		panic("unknown interval mode")
	}
	tunedTensor = true
	start := cpu()
	a := intervalModuli(n, t, P, D)
	constants := cpu() - start
	var val validator
	start = cpu()
	units := a.setup(&val)
	for i := range units {
		a.q.drop(units[i])
	}
	units = a.q.unit(val.keys[0][0], fresh())
	keys := cpu() - start
	rng := fresh()
	x, y := bitVector(t, rng), bitVector(t, rng)
	z := make(ints, t)
	for i := range z {
		z[i] = x[i] * y[i]
	}
	start = cpu()
	cx, cy := a.encryptedBits(x, t-1), a.encryptedBits(y, 1)
	enc := cpu() - start
	fmt.Printf("config scheme=%s n=%d slots=%d p=%d q=%d limbs=%d\n", name, n, t, a.p.M.BitLen(), a.q.M.BitLen(), len(a.q.mod))
	fmt.Println("primes p=", P, "q=", a.q.mod)
	fmt.Printf("SETUP constants_s=%.9f keygen_s=%.9f encrypt_two_s=%.9f public_pairs=%d pairs_per_input=2\n", constants.Seconds(), keys.Seconds(), enc.Seconds(), a.publicPairs)
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := range res {
		e := tensorEvaluator{tensorProgram: a.tensorProgram, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, a.encode(y), a.encode(z))
		res[i] = a.bitServer(&e, i, units[i], cx, cy)
		res[i].report(i)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, t)
}
