// Independent implementation of Kim’s Construction 2.
// References in comments are to the 2026/1569 full version.
package main

import (
	"fmt"
	"math/big"

	"github.com/tuneinsight/lattigo/v6/ring"
)

type automorphism struct {
	idx []int
	ct  cipher
}
type rotationKeys struct{ baby, giant []automorphism }

// Optional experiments on the public algorithms. The original modes
// retain full polynomial refreshes and both C1 connector directions.
var tunedTensor bool

type tensorProgram struct {
	axes             []axis
	addr             []int
	q, p, d          *basis
	round            *bksRound
	projectors       []projector
	keys             []rotationKeys
	half             automorphism
	pk               cipher
	gains, normalize poly
	publicPairs      int
}

func tensorBase(axes []axis) *tensorProgram {
	n, m := space(axes)
	pr := primes(54, 10, 2*m)
	q := newBasis(n, pr, tensor(axes))
	p, d := newBasis(n, pr[:5], nil), newBasis(n, pr[5:], nil)
	v := &tensorProgram{axes: axes, q: q, p: p, d: d, round: newRound(q, p, d), addr: address(axes, false)}
	v.gains = q.scalars(d.M)
	v.normalize = q.scalars(new(big.Int).ModInverse(big.NewInt(int64(m)), q.M))
	return v
}

func makeTensor() *tensorProgram {
	v := tensorBase(kimAxes())
	for j, a := range v.axes {
		z := makeProjector(a, v.q)
		z.prepare(v.q)
		check(z.count == []int{54, 19, 42}[j], "Kim projector count")
		v.projectors = append(v.projectors, z)
	}
	return v
}

func (v *tensorProgram) commonKeys(audit *validator, t *tape) (poly, func([]int) automorphism) {
	q := v.q
	sk := q.embed(t.small(q.n, 1))
	audit.keys = [][]poly{{sk}}
	v.pk = q.key(sk, nil, t, t.gaussian, nil)
	v.publicPairs = 1
	makeKey := func(g []int) automorphism {
		idx := permutation(v.axes, g)
		inv := make([]int, q.n)
		for i, j := range idx {
			inv[j] = i
		}
		image := q.permute(sk, inv)
		q.scale(image, v.gains)
		c := q.key(sk, image, t, t.gaussian, nil)
		q.put(image)
		v.publicPairs++
		return automorphism{idx, c}
	}
	return sk, makeKey
}

func (v *tensorProgram) setup(audit *validator) [2]state {
	t := fresh()
	sk, makeKey := v.commonKeys(audit, t)
	for j, a := range v.axes {
		g := []int{1, 1, 1}
		keys := rotationKeys{make([]automorphism, a.baby), make([]automorphism, a.n/a.baby)}
		for r := 1; r < a.baby; r++ {
			g[j] = a.power(r)
			keys.baby[r] = makeKey(g)
		}
		for k := 1; k < len(keys.giant); k++ {
			g[j] = a.power(a.baby * k)
			keys.giant[k] = makeKey(g)
		}
		v.keys = append(v.keys, keys)
	}
	g := make([]int, len(v.axes))
	for i, a := range v.axes {
		g[i] = (a.m + 1) / 2
	}
	v.half = makeKey(g)
	check(v.publicPairs == 33, "evaluation pairs")
	return v.q.unit(sk, t)
}

func (v *tensorProgram) encode(x ints) ints {
	check(len(x) == len(v.addr), "tensor slots")
	z := make(ints, v.q.n)
	for i, j := range v.addr {
		z[j] = x[i]
	}
	return z
}

func (v *tensorProgram) encrypt(x ints) input { return v.encryptPolynomial(v.encode(x)) }

func (v *tensorProgram) encryptPolynomial(x ints) input {
	q := v.q
	t := fresh()
	z := q.embed(x)
	q.scale(z, v.gains)
	// Public BKS OKDM: add Delta*E(x) to coordinate 1 of one
	// fresh zero encryption, and to coordinate 2 of the other.
	u, w := q.encryptZero(v.pk, t, t.gaussian, nil), q.encryptZero(v.pk, t, t.gaussian, nil)
	q.add(u.b, z)
	q.add(w.a, z)
	q.put(z)
	return input{u, w}
}

type tensorEvaluator struct {
	*tensorProgram
	measurements
	coins       *tape
	exceptional int
}

func (e *tensorEvaluator) refresh(z state) {
	if tunedTensor {
		return
	}
	e.q.rerandomize(z, e.coins)
	e.cost.refresh++
}

// A fresh scalar per numerator randomizes every coefficient before
// rounding. The two servers use the same scalar. The output release
// gets a separate full uniform shift, even after a public linear map.
func (e *tensorEvaluator) releaseCoins() *tape {
	if tunedTensor {
		return e.coins
	}
	return nil
}

func (e *tensorEvaluator) decrypt(s state, c cipher) poly {
	q := e.q
	z := q.dot2(s, c)
	if tunedTensor {
		e.round.shifted(z, e.coins)
		e.DD++
		e.outer++
		e.cost.refresh++
		return z
	}
	// A uniformly masked input pair maps onto R_q if at least one of
	// the two factors is nonzero at every root in each RNS limb.
	// If that condition fails, mask the numerator itself before rounding.
	for i, x := range c.a {
		if x == 0 && c.b[i] == 0 {
			q.shift(z, e.coins)
			e.exceptional++
			break
		}
	}
	e.round.inPlace(z)
	e.DD++
	e.outer++
	return z
}

func (e *tensorEvaluator) base(s state, c input) state {
	y := state{e.decrypt(s, c.value), e.decrypt(s, c.tag)}
	e.refresh(y)
	e.save(e.q, 0, y)
	return y
}

func (e *tensorEvaluator) rotate(s state, k automorphism) state {
	q := e.q
	z := e.decrypt(s, k.ct)
	y := state{q.permute(s.x, k.idx), q.permute(z, k.idx)}
	q.put(z)
	// Moving a common shift through the public permutation preserves
	// its distribution. Generate it at the destination coordinates.
	e.refresh(y)
	e.cost.aut++
	e.save(q, 0, y)
	return y
}

func (e *tensorEvaluator) accAxis(z, x state, w poly, a axis) {
	q := e.q
	for k, f := range q.f {
		y, t, u, v := q.limb(z.x, k), q.limb(z.tag, k), q.limb(x.x, k), q.limb(x.tag, k)
		L := a.stride * a.n
		for start := 0; start < q.n; start += L {
			for i, c := range w[k*a.n : (k+1)*a.n] {
				lo := start + i*a.stride
				for l := lo; l < lo+a.stride; l++ {
					y[l] = ring.CRed(y[l]+ring.MRed(u[l], c, f.m, f.mr), f.m)
					t[l] = ring.CRed(t[l]+ring.MRed(v[l], c, f.m, f.mr), f.m)
				}
			}
		}
	}
	e.matrix++
}

// Eqs. (17)-(18). This consumes the input share, including baby zero.
func (e *tensorEvaluator) project(x state, i int) state {
	z, k, q := e.projectors[i], e.keys[i], e.q
	b := make([]state, len(k.baby))
	b[0] = x
	for j := 1; j < len(b); j++ {
		b[j] = e.rotate(x, k.baby[j])
	}
	sum := q.empty()
	for j, row := range z.blocks {
		v := e.applyProjectorRow(z, row, b)
		if j != 0 {
			e.refresh(v)
			w := e.rotate(v, k.giant[j])
			q.drop(v)
			v = w
		}
		q.plus(sum, v)
		q.drop(v)
	}
	for _, v := range b {
		q.drop(v)
	}
	e.refresh(sum)
	e.save(q, 0, sum)
	return sum
}

func (e *tensorEvaluator) multiply(x state, c input) state {
	q := e.q
	u := e.base(x, c)
	for i := range e.projectors {
		u = e.project(u, i)
	}
	q.scale(u.x, e.normalize)
	q.scale(u.tag, e.normalize)
	e.matrix++
	y := e.rotate(u, e.half)
	q.drop(u)
	return y
}

func (e *tensorEvaluator) run(i int, u state, cx, cy input) result {
	t := cpu()
	var y, z state
	var out result
	out.load = e.measure(func() { y = e.base(u, cy) })
	e.saveValue(e.q, y)
	out.mult = e.measure(func() { z = e.multiply(y, cx) })
	e.saveValue(e.q, z)
	e.q.drop(y)
	now := cpu()
	out.output = e.q.output(z.x, i, e.addr, e.releaseCoins())
	out.release = cpu() - now
	e.q.drop(z)
	out.audit = e.audit
	out.total = cpu() - t
	check(out.mult.aut == 32 && out.mult.DD == 34 && out.mult.matrix == 116 && out.mult.outer == 34, "Kim Table 2")
	return out
}

func tensorRun() {
	start := cpu()
	v := makeTensor()
	constants := cpu() - start
	var val validator
	start = cpu()
	units := v.setup(&val)
	setup := cpu() - start
	t := fresh()
	slots := len(v.addr)
	x, y := t.small(slots, 3), t.small(slots, 3)
	z := make(ints, slots)
	for j := range z {
		z[j] = x[j] * y[j]
	}
	start = cpu()
	cx, cy := v.encrypt(x), v.encrypt(y)
	enc := cpu() - start
	printHeader("tensor", v.q.n, slots, nil, v.p, v.q, constants, setup, enc, v.publicPairs, 2)
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := 0; i < 2; i++ {
		e := tensorEvaluator{tensorProgram: v, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, v.encode(y), v.encode(z))
		res[i] = e.run(i, units[i], cx, cy)
		res[i].report(i)
		fmt.Printf("rounding server=%d extra_shifts=%d\n", i, e.exceptional)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, slots)
}
