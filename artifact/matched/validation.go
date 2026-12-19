package main

import (
	"fmt"
	"math/big"
	"slices"
	"time"

	"golang.org/x/sys/unix"
)

// CPU time charges the Go runtime, allocator and collector to both
// implementations. Bind the process to one CPU with GOMAXPROCS=1.
func cpu() time.Duration {
	var c unix.Timespec
	must(unix.ClockGettime(unix.CLOCK_PROCESS_CPUTIME_ID, &c))
	return time.Duration(c.Nano())
}

type cost struct {
	DD, aut, outer, matrix, scalar, prepared, inner, reset, refresh int
}

func (c cost) fields() string {
	return fmt.Sprintf("dd=%d switches=%d ct_share=%d outer=%d public_components=%d scalar_components=%d prep_scalings=%d inner=%d resets=%d refresh=%d", c.DD, c.aut, 2*c.DD, c.outer, 2*c.matrix, 2*c.scalar, c.prepared, c.inner, c.reset, c.refresh)
}

type record struct {
	cost
	prep, run time.Duration
}
type result struct {
	load, mult            record
	release, audit, total time.Duration
	output                poly
}

func (r result) report(i int) {
	for j, c := range []record{r.load, r.mult} {
		fmt.Printf("instruction server=%d id=%d %s prep_s=%.9f eval_s=%.9f\n", i, j, c.fields(), c.prep.Seconds(), c.run.Seconds())
	}
	fmt.Printf("server id=%d total_s=%.9f release_s=%.9f audit_s=%.9f\n", i, r.total.Seconds(), r.release.Seconds(), r.audit.Seconds())
}

type observer func(b *basis, k int, v state)
type validator struct {
	offsets map[*basis]int // optional audit projections from the joint auxiliary ring
	keys    [][]poly
	// A tag difference check is equivalent to comparing the two local
	// residuals tag_b - s*value_b at every evaluation point and limb.
	saved      []poly
	savedKey   []int
	savedBasis []*basis
	seen       int
}

func (v *validator) observe(server int) observer {
	return func(b *basis, k int, x state) {
		key := v.keys[k]
		var s poly
		if off, ok := v.offsets[b]; ok {
			s = key[1][off : off+b.size()]
		} else {
			for _, p := range key {
				if len(p) >= b.size() {
					s = p[:b.size()]
					break
				}
			}
		}
		check(s != nil, "audit key")
		r := b.mul(x.x, s)
		b.sub(r, x.tag)
		if server == 0 {
			v.saved = append(v.saved, r)
			v.savedKey = append(v.savedKey, k)
			v.savedBasis = append(v.savedBasis, b)
		} else {
			j := v.seen
			if j >= len(v.saved) || b != v.savedBasis[j] || k != v.savedKey[j] || !slices.Equal(v.saved[j], r) {
				panic(fmt.Sprintf("mismatch in tag %d under key %d", j, k))
			}
			b.put(r)
			v.saved[j] = nil
			v.seen++
		}
	}
}

func (v *validator) verify(left, right result, x, y ints) {
	check(v.seen == len(v.saved) && v.seen > 0, "tag count")
	check(len(x) == len(y) && len(x) == len(left.output) && len(x) == len(right.output), "slot count")
	for i := range x {
		check((left.output[i]+right.output[i])%257 == uint64(x[i]*y[i]+257)%257, "slot mismatch")
	}
}

// This check reconstructs both memory states outside the timed release.
// It also checks every coefficient outside the selected support.
type vectorCheck struct {
	saved []poly
	seen  int
}
type vectorObserver func(b *basis, x poly)

func (v *vectorCheck) observe(server int, values ...ints) vectorObserver {
	return func(b *basis, x poly) {
		if server == 0 {
			v.saved = append(v.saved, b.copy(x))
			return
		}
		j := v.seen
		check(j < len(values) && j < len(v.saved), "vector count")
		z := b.copy(x)
		b.sub(z, v.saved[j])
		b.inverse(z)
		for k, f := range b.f {
			for i, a := range values[j] {
				if z[k*b.n+i] != f.signed(a) {
					panic(fmt.Sprintf("coefficient %d of vector %d", i, j))
				}
			}
		}
		b.put(z)
		b.put(v.saved[j])
		v.saved[j] = nil
		v.seen++
	}
}

// For a transient CRT memory the full polynomial, rather than its
// coefficient decoding as a short integer vector, is the reference.
func (v *vectorCheck) observePoly(server int, want []poly) vectorObserver {
	return func(b *basis, x poly) {
		if server == 0 {
			v.saved = append(v.saved, b.copy(x))
			return
		}
		j := v.seen
		check(j < len(v.saved) && j < len(want), "polynomial count")
		u := v.saved[j]
		b.add(u, want[j])
		check(slices.Equal(x, u), "polynomial difference")
		b.put(u)
		v.saved[j] = nil
		v.seen++
	}
}

type measurements struct {
	cost
	audit, prep time.Duration
	tag         observer
	vector      vectorObserver
}

func (m *measurements) save(b *basis, k int, v state) {
	if m.tag == nil {
		return
	}
	t := cpu()
	m.tag(b, k, v)
	m.audit += cpu() - t
}

func (m *measurements) saveValue(b *basis, v state) {
	t := cpu()
	m.vector(b, v.x)
	m.audit += cpu() - t
}

func (m *measurements) measure(fn func()) record {
	before := m.audit
	t := cpu()
	m.cost = cost{}
	m.prep = 0
	fn()
	return record{m.cost, m.prep, cpu() - t - (m.audit - before) - m.prep}
}

func (b *basis) output(z poly, server int, indices []int, t *tape) poly {
	a := b.copy(z)
	// The tensor primitive supplies the common final refresh itself.
	if t != nil {
		b.shift(a, t)
	}
	b.inverse(a)
	var c composer
	out := make(poly, len(indices))
	for i, j := range indices {
		h := b.compose(a, j, true, &c)
		if server == 0 {
			h.Neg(h)
		}
		out[i] = modU(h, 257)
	}
	b.put(a)
	return out
}

func (b *basis) unit(s poly, t *tape) [2]state {
	one := b.scalar(big.NewInt(1))
	out := b.shareUnit(s, one, t)
	b.put(one)
	return out
}

func (b *basis) shareUnit(s, one poly, t *tape) [2]state {
	a := state{b.uniform(t), b.uniform(t)}
	c := state{b.copy(a.x), b.copy(a.tag)}
	b.add(c.x, one)
	b.acc(c.tag, one, s)
	return [2]state{a, c}
}

func printHeader(scheme string, n, slots int, t, p, q *basis, constants, keys, enc time.Duration, pairs, inputs int) {
	var z int
	if t != nil {
		z = t.M.BitLen()
	}
	target := 180
	if scheme == "residue128" {
		target = 128
	}
	if scheme == "interval175" {
		target = 40
	}
	fmt.Printf("config scheme=%s n=%d slots=%d t=%d p=%d q=%d limbs=%d bound_target=%d\n", scheme, n, slots, z, p.M.BitLen(), q.M.BitLen(), len(q.mod), target)
	for i, b := range []*basis{t, p, q} {
		if b == nil {
			continue
		}
		fmt.Print([]string{"t", "p", "q"}[i])
		for _, m := range b.mod {
			fmt.Printf(" %d", m)
		}
		fmt.Println()
	}
	fmt.Printf("SETUP constants_s=%.9f keygen_s=%.9f encrypt_two_s=%.9f public_pairs=%d pairs_per_input=%d\n", constants.Seconds(), keys.Seconds(), enc.Seconds(), pairs, inputs)
}

func printCheck(val *validator, vc *vectorCheck, slots int) {
	var u unix.Rusage
	must(unix.Getrusage(unix.RUSAGE_SELF, &u))
	check(vc.seen == len(vc.saved) && (vc.seen >= 2 && vc.seen <= 4), "decoded memories")
	fmt.Printf("verified tag_checks=%d coefficients=%d slot_checks=%d modulus=257 peak_kib=%d ok=1\n", val.seen, vc.seen*val.savedBasis[0].n, slots, u.Maxrss)
}
