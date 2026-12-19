// Shared arithmetic for the matched SIMD experiments. Coefficients are
// ordinary residues. Evaluations are Montgomery residues at primitive roots.
package main

import (
	"crypto/aes"
	streamcipher "crypto/cipher"
	"crypto/rand"
	"encoding/binary"
	"io"
	"math/big"
	"math/bits"

	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/utils/sampling"
)

type poly []uint64
type ints []int64
type state struct{ x, tag poly }
type cipher struct{ b, a poly }
type input struct{ value, tag cipher }

func check(ok bool, msg string) {
	if !ok {
		panic(msg)
	}
}

func must(err error) {
	if err != nil {
		panic(err)
	}
}

func bigU(x uint64) *big.Int { return new(big.Int).SetUint64(x) }

func modU(x *big.Int, m uint64) uint64 { return new(big.Int).Mod(x, bigU(m)).Uint64() }

func pow(x, e, m uint64) uint64 { return new(big.Int).Exp(bigU(x), bigU(e), bigU(m)).Uint64() }

func primes(width, count, step int) []uint64 {
	limit := uint64(1) << width
	q := (limit-2)/uint64(step)*uint64(step) + 1
	var out []uint64
	for ; len(out) < count; q -= uint64(step) {
		check(q > limit/2, "exhausted split primes")
		if bigU(q).ProbablyPrime(20) {
			out = append(out, q)
		}
	}
	return out
}

type field struct {
	m, mr uint64
	br    [2]uint64
}

func newField(m uint64) field {
	check(m < 1<<60 && m > 1<<20 && bigU(m).ProbablyPrime(20), "prime width")
	return field{m, ring.GenMRedConstant(m), ring.GenBRedConstant(m)}
}

func (f field) mont(x uint64) uint64 { return ring.MForm(x, f.m, f.br) }

func (f field) mul(x, y uint64) uint64 { return ring.MRed(x, y, f.m, f.mr) }

func (f field) signed(x int64) uint64 {
	if x < 0 {
		return f.m - uint64(-x)
	}
	return uint64(x)
}

// The main runs use Lattigo for all streams. The two local evaluations start
// with independent readers keyed by the same fresh 256-bit seed.
type seed [32]byte

func randomKey() (k seed) { _, err := rand.Read(k[:]); must(err); return }

type tape struct {
	r   io.Reader
	buf [1 << 16]byte
	pos int
}

func stream(k seed) *tape {
	r, err := sampling.NewKeyedPRNG(k[:])
	must(err)
	t := &tape{r: r}
	t.pos = len(t.buf)
	return t
}

func fresh() *tape { return stream(randomKey()) }

// Sensitivity experiment: change only the common shifts to AES-256-CTR.
var aesShifts bool

type ctrReader struct{ streamcipher.Stream }

func (r ctrReader) Read(p []byte) (int, error) {
	clear(p)
	r.XORKeyStream(p, p)
	return len(p), nil
}

func shifts(key seed) *tape {
	if !aesShifts {
		return stream(key)
	}
	block, err := aes.NewCipher(key[:])
	must(err)
	t := &tape{r: ctrReader{streamcipher.NewCTR(block, make([]byte, aes.BlockSize))}}
	t.pos = len(t.buf)
	return t
}

func (t *tape) word() uint64 {
	if t.pos == len(t.buf) {
		_, err := io.ReadFull(t.r, t.buf[:])
		must(err)
		t.pos = 0
	}
	a := binary.LittleEndian.Uint64(t.buf[t.pos:])
	t.pos += 8
	return a
}

func (t *tape) small(n, h int) ints {
	a := make(ints, n)
	span := uint64(2*h + 1)
	threshold := (-span) % span
	for j := range a {
		x := t.word()
		hi, lo := bits.Mul64(x, span)
		for lo < threshold {
			hi, lo = bits.Mul64(t.word(), span)
		}
		a[j] = int64(hi) - int64(h)
	}
	return a
}

func (t *tape) binomial(n int) ints {
	a := make(ints, n)
	const mask = (1 << 21) - 1
	for j := range a {
		x := t.word()
		a[j] = int64(bits.OnesCount64(x&mask) - bits.OnesCount64((x>>21)&mask))
	}
	return a
}

type transform interface {
	forward([]uint64)
	inverse([]uint64)
}

type basis struct {
	n       int
	mod     []uint64
	f       []field
	ft      []transform
	M, half *big.Int
	quot    []*big.Int
	inv     []uint64
	// Single-threaded scratch. Evaluation keys and published constants never
	// enter this pool. Only buffers whose owner has finished are recycled.
	free []poly
}

func newBasis(n int, p []uint64, build func(field) transform) *basis {
	check(n > 0 && len(p) > 0 && len(p) <= 128, "basis shape")
	b := &basis{n: n, mod: p, M: big.NewInt(1)}
	for _, m := range p {
		f := newField(m)
		b.f = append(b.f, f)
		if build != nil {
			b.ft = append(b.ft, build(f))
		}
		b.M.Mul(b.M, bigU(m))
	}
	b.half = new(big.Int).Rsh(b.M, 1)
	for i, m := range p {
		q := new(big.Int).Quo(b.M, bigU(m))
		h := modU(q, m)
		check(h > 0, "repeated prime")
		b.quot = append(b.quot, q)
		b.inv = append(b.inv, b.f[i].mont(pow(h, m-2, m)))
	}
	return b
}

func (b *basis) size() int { return b.n * len(b.f) }

func (b *basis) take() poly {
	l := len(b.free)
	if l == 0 {
		return make(poly, b.size())
	}
	z := b.free[l-1]
	b.free[l-1] = nil
	b.free = b.free[:l-1]
	return z
}

func (b *basis) zero() poly { a := b.take(); clear(a); return a }

func (b *basis) copy(a poly) poly {
	check(len(a) == b.size(), "copy")
	v := b.take()
	copy(v, a)
	return v
}

func (b *basis) put(a poly) {
	check(len(a) == b.size() && cap(a) == len(a), "invalid recycled buffer")
	if len(b.free) < 16 {
		for _, old := range b.free {
			check(&old[0] != &a[0], "duplicate recycled buffer")
		}
		b.free = append(b.free, a)
	}
}

func (b *basis) drop(z state) { b.put(z.x); b.put(z.tag) }

func (b *basis) limb(x poly, i int) poly { return x[i*b.n : (i+1)*b.n] }

func (b *basis) uniform(t *tape) poly {
	a := b.take()
	for k, p := range b.mod {
		z := b.limb(a, k)
		mask := uint64(1)<<bits.Len64(p) - 1
		for j := range z {
			x := t.word() & mask
			for x >= p {
				x = t.word() & mask
			}
			z[j] = x
		}
	}
	return a
}

func (b *basis) forward(a poly) {
	check(len(a) == b.size() && len(b.ft) == len(b.f), "forward transform")
	for k, ft := range b.ft {
		ft.forward(b.limb(a, k))
	}
}

func (b *basis) inverse(a poly) {
	check(len(a) == b.size() && len(b.ft) == len(b.f), "inverse transform")
	for k, ft := range b.ft {
		ft.inverse(b.limb(a, k))
	}
}

func (b *basis) embed(x ints) poly {
	check(len(x) == b.n, "embedding")
	a := b.take()
	for k, f := range b.f {
		z := b.limb(a, k)
		for i, v := range x {
			z[i] = f.signed(v)
		}
	}
	b.forward(a)
	return a
}

func (b *basis) scalars(x *big.Int) poly {
	a := make(poly, len(b.f))
	for k, f := range b.f {
		a[k] = f.mont(modU(x, f.m))
	}
	return a
}

func (b *basis) scalar(x *big.Int) poly {
	v := b.take()
	for k, c := range b.scalars(x) {
		z := b.limb(v, k)
		for j := range z {
			z[j] = c
		}
	}
	return v
}

func (b *basis) scale(x, w poly) {
	check(len(x) == b.size() && len(w) == len(b.f), "scale")
	for k, f := range b.f {
		v := b.limb(x, k)
		c := w[k]
		for i := range v {
			v[i] = ring.MRed(v[i], c, f.m, f.mr)
		}
	}
}

func (b *basis) add(x, y poly) {
	check(len(x) == b.size() && len(x) == len(y), "addition")
	for k, m := range b.mod {
		u, v := b.limb(x, k), b.limb(y, k)
		for j := range u {
			u[j] = ring.CRed(u[j]+v[j], m)
		}
	}
}

func (b *basis) sub(x, y poly) {
	check(len(x) == b.size() && len(x) == len(y), "subtraction")
	for k, m := range b.mod {
		u, v := b.limb(x, k), b.limb(y, k)
		for j := range u {
			u[j] = ring.CRed(u[j]+m-v[j], m)
		}
	}
}

func (b *basis) acc(z, x, y poly) {
	check(len(x) == b.size() && len(y) == len(x) && len(z) == len(x), "product accumulation")
	for k, f := range b.f {
		a, u, v := b.limb(z, k), b.limb(x, k), b.limb(y, k)
		for j := range a {
			a[j] = ring.CRed(a[j]+ring.MRed(u[j], v[j], f.m, f.mr), f.m)
		}
	}
}

func (b *basis) mul(x, y poly) poly {
	check(len(x) == b.size() && len(x) == len(y), "product")
	z := b.take()
	for k, f := range b.f {
		a, u, v := b.limb(z, k), b.limb(x, k), b.limb(y, k)
		for j := range a {
			a[j] = ring.MRed(u[j], v[j], f.m, f.mr)
		}
	}
	return z
}

func (b *basis) dot(s state, c cipher) poly {
	z := b.mul(s.x, c.b)
	b.acc(z, s.tag, c.a)
	return z
}

func (b *basis) shift(a poly, t *tape) {
	z := b.uniform(t)
	b.add(a, z)
	b.put(z)
}

func (b *basis) rerandomize(s state, t *tape) { b.shift(s.x, t); b.shift(s.tag, t) }

func (b *basis) plus(z, x state) { b.add(z.x, x.x); b.add(z.tag, x.tag) }

func (b *basis) empty() state { return state{b.zero(), b.zero()} }

func (b *basis) permute(a poly, idx []int) poly {
	check(len(idx) == b.n, "permutation")
	z := b.take()
	for k := range b.f {
		out, in := b.limb(z, k), b.limb(a, k)
		for j, v := range idx {
			out[j] = in[v]
		}
	}
	return z
}

// Public-key encryption of zero and the two public one-coordinate
// translations used by the BKS KDM oracle.
type sampler func(int) ints

func (b *basis) key(s, msg poly, t *tape, err sampler, scale poly) cipher {
	return b.keyWithBase(b.uniform(t), s, msg, t, err, scale)
}

// a is immutable public data. In the leveled scheme a base can be shared
// across *different* encryption keys, never twice under the same one.
func (b *basis) keyWithBase(a, s, msg poly, t *tape, err sampler, scale poly) cipher {
	v := b.embed(err(b.n))
	if scale != nil {
		b.scale(v, scale)
	}
	if msg != nil {
		b.add(v, msg)
	}
	for k, f := range b.f {
		u, y, z := b.limb(a, k), b.limb(s, k), b.limb(v, k)
		for j := range z {
			z[j] = ring.CRed(z[j]+f.m-ring.MRed(u[j], y[j], f.m, f.mr), f.m)
		}
	}
	return cipher{v, a}
}

func (b *basis) encryptZero(pk cipher, t *tape, err sampler, scale poly) cipher {
	rho := b.embed(t.small(b.n, 1))
	part := func(k poly) poly {
		v := b.embed(err(b.n))
		if scale != nil {
			b.scale(v, scale)
		}
		b.acc(v, rho, k)
		return v
	}
	c := cipher{part(pk.b), part(pk.a)}
	b.put(rho)
	return c
}
