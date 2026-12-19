package main

import "math/big"

// keyStream is held by setup alone. It can supply one multiplication's
// public data at a time. The servers get a level, never a pointer to this
// object. Old levels and their tag secrets leave the live set immediately.
type keyStream struct {
	a              *denseProgram
	coins          *tape
	owner, s       poly
	secret         ints
	open           []poly // uniform second components, independent of every secret
	shared         bool
	cursor, bodies int
	perms          map[int][2][]int
}

func newKeyStream(a *denseProgram, shareBases bool) *keyStream {
	q := a.q
	k := &keyStream{a: a, coins: fresh(), shared: shareBases, perms: make(map[int][2][]int)}
	if !a.perLevel {
		k.owner = q.embed(k.coins.small(q.n, 1))
		// A universal input key has its own independent base.
		a.pk = q.key(k.owner, nil, k.coins, k.coins.binomial, a.ps)
		a.publicPairs = 1
	}
	k.secret = k.coins.small(q.n, 1)
	k.s = q.embed(k.secret)
	return k
}

// Only the external verifier needs the secret in the other bases.
func (k *keyStream) observeSecret(val *validator, x ints) {
	if val == nil {
		return
	}
	tk := []poly{k.a.p.embed(x)}
	if k.a.auxiliary != nil {
		tk = append(tk, k.a.auxiliary.embed(x))
	}
	val.keys = append(val.keys, tk)
}

func (k *keyStream) current() poly { return k.a.p.embed(k.secret) }

// Every set of samples under a given s uses a prefix of
// the pool without repeating indices. Only advance resets the cursor.
func (k *keyStream) enc(msg, scale poly) cipher {
	a := k.a
	a.publicPairs++
	k.bodies++
	if !k.shared {
		return a.q.key(k.s, msg, k.coins, k.coins.binomial, scale)
	}
	if k.cursor == len(k.open) {
		k.open = append(k.open, a.q.uniform(k.coins))
	}
	base := k.open[k.cursor]
	k.cursor++
	return a.q.keyWithBase(base, k.s, msg, k.coins, k.coins.binomial, scale)
}

func (k *keyStream) advance(next poly) {
	k.a.q.put(k.s)
	k.s = next
	k.cursor = 0
}

func (k *keyStream) next(val *validator) (poly, int) {
	x := k.coins.small(k.a.q.n, 1)
	k.secret = x
	k.observeSecret(val, x)
	id := -1
	if val != nil {
		id = len(val.keys) - 1
	}
	return k.a.q.embed(x), id
}

func (k *keyStream) shift(group []int, scale poly, val *validator) edge {
	q := k.a.q
	sp, id := k.next(val)
	e := edge{id: id, images: make([]automorphism, len(group))}
	for j, g := range group {
		pair, ok := k.perms[g]
		if !ok {
			pair[0] = negPerm(q.n, g)
			pair[1] = make([]int, q.n)
			for i, v := range pair[0] {
				pair[1][v] = i
			}
			k.perms[g] = pair
		}
		u := q.permute(sp, pair[1])
		e.images[j] = automorphism{pair[0], k.enc(u, scale)}
		q.put(u)
	}
	k.advance(sp)
	return e
}

func (k *keyStream) linear(i int, val *validator) linear {
	a := k.a
	M := a.maps[i]
	baby := k.shift(M.baby, a.ps, val)
	scale := a.ps
	if i == 3 {
		scale = a.ts
	}
	return linear{baby, k.shift(M.giant, scale, val)}
}

func (k *keyStream) bridge(val *validator) bridge {
	a, q := k.a, k.a.q
	sp, id := k.next(val)
	if a.direct {
		// Both public samples are under the current key. The only
		// nonzero message is the next independent key.
		a.pk = k.enc(nil, a.ps)
		a.link = k.enc(sp, a.ps)
		k.advance(sp)
		return bridge{id: id}
	}
	if len(a.gadget) != 0 {
		return k.crtBridge(sp, id)
	}
	check(!a.perLevel, "per-level input needs a CRT bridge")
	b := bridge{id: id}
	u, v, w := q.copy(k.owner), q.copy(sp), q.mul(k.owner, sp)
	radix := q.scalars(new(big.Int).Lsh(big.NewInt(1), uint(a.digitBits)))
	for j := 0; j < a.digits; j++ {
		if j != 0 {
			q.scale(u, radix)
			q.scale(v, radix)
			q.scale(w, radix)
		}
		b.u = append(b.u, k.enc(u, a.ps))
		b.v = append(b.v, k.enc(v, a.ps))
		b.w = append(b.w, k.enc(w, a.ps))
	}
	q.put(u)
	q.put(v)
	q.put(w)
	k.advance(sp)
	return b
}

func (k *keyStream) level(forward, reverse bool, val *validator) (l level) {
	if forward {
		l.maps[0] = k.linear(0, val)
		l.maps[1] = k.linear(1, val)
	}
	l.input = k.bridge(val)
	if reverse {
		l.maps[2] = k.linear(2, val)
		l.maps[3] = k.linear(3, val)
	}
	return
}

func (k *keyStream) bytes() int64 {
	words := k.bodies + len(k.open)
	if !k.shared {
		words = 2 * k.bodies
	}
	if !k.a.perLevel {
		words += 2
	}
	return int64(words) * int64(k.a.q.size()) * 8
}
