package main

import (
	"errors"
	"flag"
	"fmt"
	"runtime"
	"slices"
	"time"

	"golang.org/x/sys/unix"
)

func programCLI(command string, args []string) error {
	c := config{product: command == "product", private: command == "private"}
	flags := flag.NewFlagSet(command, flag.ContinueOnError)
	planOnly := flags.Bool("plan-only", false, "print bounds and counters without running setup or evaluation")
	flags.IntVar(&c.logN, "logN", 8, "log2 of the number of slots (8..16)")
	if !c.product {
		flags.IntVar(&c.window, "window", 1+boolInt(c.private), "bits per digit (1..4)")
		flags.IntVar(&c.bits, "bits", 16, "unsigned input width in bits")
		if !c.private {
			flags.Uint64Var(&c.threshold, "threshold", 0, "public strict upper threshold (default 0xa5a5... truncated to width)")
		}
		if command == "plan" {
			flags.BoolVar(&c.private, "private", false, "plan a comparison of two encrypted operands")
		}
	} else {
		c.bits, c.window = 3, 1
		flags.BoolVar(&c.again, "again", false, "release xy, multiply restored memory by a fresh z and release xyz")
	}
	flags.IntVar(&c.target, "target", 180, "negative log2 of the maximum arithmetic failure probability")
	flags.StringVar(&c.engine, "engine", "auto", "auto, dense (reset after every digit or input), single (one CRT branch), or blocked (multiple branches)")
	flags.BoolVar(&c.shared, "shared", true, "share uniform encryption bases across distinct keys")
	flags.BoolVar(&c.universal, "universal", false, "use one input key for arbitrary use across levels")
	flags.BoolVar(&c.direct, "direct", false, "prepare both encrypted coordinates at the client")
	flags.BoolVar(&c.outputOnly, "output-only", false, "release the final slot shares directly, without restoring memory")
	flags.BoolVar(&c.minSwitches, "min-switches", false, "minimize switch count instead of weighting the cost of lifts")
	flags.BoolVar(&c.audit, "audit", false, "also inspect internal tag invariants in the local test harness")
	if err := flags.Parse(args); err != nil {
		if errors.Is(err, flag.ErrHelp) {
			return nil
		}
		return err
	}
	if flags.NArg() != 0 {
		return fmt.Errorf("unexpected positional arguments")
	}
	supplied := false
	flags.Visit(func(f *flag.Flag) {
		if f.Name == "threshold" {
			supplied = true
		}
	})
	if supplied && c.private {
		return fmt.Errorf("private comparison has no threshold")
	}
	if !supplied && !c.product && !c.private && c.bits >= 1 && c.bits <= 64 {
		c.threshold = uint64(0xa5a5a5a5a5a5a5a5) & (uint64(1)<<c.bits - 1)
	}
	p, err := makePlan(c)
	if err != nil {
		return err
	}
	p.report(c)
	if command == "plan" || *planOnly {
		return nil
	}
	aesShifts = true
	fmt.Printf("backend go=%s gomaxprocs=%d shifts=aes256ctr ifma=%t audit=%t\n", runtime.Version(), runtime.GOMAXPROCS(0), hasIFMA, c.audit)
	runProgram(p, c, true)
	return nil
}

func (p plan) report(c config) {
	inputs, _ := c.counts()
	kind := "compare"
	if c.product {
		kind = "product"
	} else if c.private {
		kind = "private"
	}
	first, _ := p.reverseAt(0)
	fmt.Printf("schedule weighted=%t first_reverse_digits=%d again=%t output_only=%t\n", p.weighted, first, c.again, c.outputOnly)
	if c.product {
		fmt.Println("data domain=signed minimum=-3 maximum=3 distribution=uniform")
	} else if c.private {
		fmt.Println("data domain=unsigned mode=encrypted-pair")
	} else {
		fmt.Println("data domain=unsigned mode=public-threshold")
	}
	fmt.Printf("plan op=%s engine=%s n=%d bits=%d window=%d threshold=%d branches=%d blocks=%v q_bits=%d p_bits=%d t_bits=%d digits=%v shared=%t per_level=%t reverse_digits=%d direct=%t\n",
		kind, p.name, p.n, c.bits, c.window, c.threshold, len(p.factors), p.blocks, productOf(p.Q).BitLen(), productOf(p.P).BitLen(), productOf(p.joint()).BitLen(), p.bridge, c.shared, p.perLevel, p.rev, p.direct)
	fmt.Printf("estimate switches=%d base_products=%d outer=%d public_components=%d public_bytes=%d input_bytes_per_slot=%d target=%d certified_bits=%d approx_log2=%.4f\n",
		p.switches, p.products, p.lifts, 2*p.matrix, p.publicBytes(p.bodies, p.bases), 16*len(p.Q)*inputs*len(p.factors)*(1+boolInt(p.direct)), c.target, p.confidence, -p.negLog)
}

// Fixed public matrices are shared across all depths. Each part uses its
// own auxiliary modulus. The final switches use the product of all moduli.
func (p plan) compile() *residueProgram {
	h := ordering(bitsOfPower(p.n))
	t := newBasis(p.n, p.joint(), neg(p.n))
	base := newBasis(p.n, p.P, neg(p.n))
	q := newBasis(p.n, p.Q, neg(p.n))
	a := &denseProgram{mode: generic, h: h, t: t, p: base, q: q, addr: make([]int, p.n)}

	a.perLevel = p.perLevel
	a.direct = p.direct
	a.ps = q.scalars(base.M)
	a.ts = q.scalars(t.M)
	a.radix = q.scalars(power2(p.revBits))
	a.pq, a.qp, a.tp = newChange(base, q), newChange(q, base), newChange(t, base)
	a.auxiliary = t
	for i := range a.addr {
		a.addr[i] = i
	}
	prog := &residueProgram{common: a, offsets: map[*basis]int{t: 0}}
	off := 0
	for _, primes := range p.factors {
		part := *a
		b := newBasis(p.n, primes, neg(p.n))
		part.t, part.tq, part.qt, part.branch = b, newChange(b, q), newChange(q, b), true
		prog.offsets[b] = off
		off += b.size()
		for j, sh := range p.groups {
			if p.outputOnly {
				break
			}
			if len(p.blocks) == 1 && j < 2 {
				continue
			}
			dst := base
			if j == 3 {
				dst = q
			}
			part.maps[j] = makeMatrix(h, sh, b, dst)
			part.maps[j].prepareRows(dst)
		}
		prog.parts = append(prog.parts, &part)
	}
	a.maps = prog.parts[0].maps
	return prog
}

// A load or fused first product needs fewer reverse digits. Only the
// small horizontal table changes. Keep the giant offsets and the large
// vertical table, so the new schedule needs no second full-size table.
func (p plan) firstBlock(r *residueProgram) func() {
	if p.firstRev == 0 || p.firstRev == p.rev {
		return func() {}
	}
	check(len(r.parts) == 1, "first digit schedule")
	v := r.parts[0]
	old, scale := v.maps[2], v.radix
	m, w := p.reverseAt(0)
	sh := p.groups[2]
	sh.out, sh.digits, sh.radixBits = m, m, w
	v.maps[2] = makeMatrix(v.h, sh, v.t, v.p)
	v.maps[2].prepareRows(v.p)
	v.radix = v.q.scalars(power2(w))
	return func() { v.maps[2] = old; v.radix = scale }
}

// Each server carries one state between blocks and one per branch inside
// a block. The only cross-branch operation is local CRT recombination.
type memory []state

func (s memory) drop(b *basis) {
	for _, v := range s {
		b.drop(v)
	}
}
func (s memory) offset(b *basis, unit state, add bool) {
	for _, v := range s {
		if add {
			b.plus(v, unit)
		} else {
			b.sub(v.x, unit.x)
			b.sub(v.tag, unit.tag)
		}
	}
}
func (r *residueProgram) step(e *denseEvaluator, in memory, c, offset []input, unit state, l level, pre, post bool) memory {
	return r.mapBranches(e, l.maps[3].giant.id, post, func(j int) state {
		x := in[0]
		if len(in) > 1 {
			x = in[j]
		}
		var d input
		if offset != nil {
			d = offset[j]
		}
		return e.applySum(x, c[j], l, pre, post, unit, d)
	})
}

func (r *residueProgram) mapBranches(e *denseEvaluator, id int, post bool, run func(int) state) memory {
	a := r.common
	var sum state
	if post {
		sum = a.t.empty()
	}
	out := make(memory, 0, len(r.parts))
	off := 0
	for j, part := range r.parts {
		e.denseProgram = part
		z := run(j)
		if !post {
			out = append(out, z)
			continue
		}
		copy(sum.x[off:], z.x)
		copy(sum.tag[off:], z.tag)
		off += part.t.size()
		part.t.drop(z)
	}
	e.denseProgram = a
	if !post {
		return out
	}
	check(off == a.t.size(), "partial CRT")
	e.save(a.t, id, sum)
	y := e.takeState(a.tp, sum)
	e.reset++
	e.save(a.p, id, y)
	return memory{y}
}

func (k *keyStream) units(split bool) [2]state {
	p := k.a.p
	s := k.current()
	defer p.put(s)
	if split {
		return p.unit(s, k.coins)
	}
	v := make(ints, p.n)
	for i := range v {
		v[i] = 1
	}
	one := p.embed(v)
	out := p.shareUnit(s, one, k.coins)
	p.put(one)
	return out
}

// The all-input workload is a random permutation. In smaller runs include
// both sides of the threshold and both endpoints whenever they exist.
func examples(c config) []uint64 {
	n := 1 << c.logN
	mask := uint64(1)<<c.bits - 1
	x := make([]uint64, n)
	t := fresh()
	for i := range x {
		if c.logN >= c.bits {
			x[i] = uint64(i) & mask
		} else {
			x[i] = t.word() & mask
		}
	}
	if c.logN < c.bits {
		x[0], x[1], x[2], x[3], x[4] = 0, mask, c.threshold, (c.threshold-1)&mask, (c.threshold+1)&mask
	}
	for i := n - 1; i > 0; i-- {
		m := uint64(i + 1)
		j := t.word()
		for j < (-m)%m {
			j = t.word()
		}
		x[i], x[j%m] = x[j%m], x[i]
	}
	return x
}

// Audit-only routine. It is called after both evaluations and never
// passes a clear value, key or test result to either server.
func (r *residueProgram) verifyBoundary(y [2]memory, key poly, want ints, split bool) {
	p := r.common.p
	for i, v := range y[0] {
		w := y[1][i]
		x, tag := p.copy(w.x), p.copy(w.tag)
		p.sub(x, v.x)
		p.sub(tag, v.tag)
		ref := p.mul(key, x)
		check(slices.Equal(ref, tag), "incorrect tag at program boundary")
		p.put(tag)
		p.put(ref)
		if split {
			s := r.parts[i]
			u := newChange(p, s.t).lift(x, nil)
			for k, f := range s.t.f {
				limb := s.t.limb(u, k)
				for j, lane := range s.h.slot {
					check(limb[reversed(j, p.n)] == f.mont(f.signed(want[lane])), "incorrect split slot")
				}
			}
			s.t.put(u)
		} else {
			u := p.embed(want)
			check(slices.Equal(x, u), "incorrect coefficient memory")
			p.put(u)
		}
		p.put(x)
	}
	p.put(key)
}

type execution struct {
	setup, encrypt, common, check time.Duration
	constants                     time.Duration
	cpu, prep, out                [2]time.Duration
	public, private               int64
	ops                           cost
	accepted                      int
	tagChecks, boundaries         int
}

func (report *execution) show(n int, wall time.Duration) {
	var usage unix.Rusage
	must(unix.Getrusage(unix.RUSAGE_SELF, &usage))
	fmt.Printf("cost %s public_bytes=%d units_per_server_B=%d\n", report.ops.fields(), report.public, report.private)
	var total time.Duration
	for i, elapsed := range report.cpu {
		fmt.Printf("server id=%d evaluation_s=%.9f preparation_s=%.9f release_s=%.9f\n", i, elapsed.Seconds(), report.prep[i].Seconds(), report.out[i].Seconds())
		total += elapsed + report.prep[i] + report.out[i] + report.common
	}
	fmt.Printf("summary setup_s=%.9f constants_s=%.9f dealer_s=%.9f client_s=%.9f common_s=%.9f audit_s=%.9f us_per_slot=%.6f wall_s=%.6f peak_kib=%d\n", report.setup.Seconds(), report.constants.Seconds(), (report.setup - report.constants).Seconds(), report.encrypt.Seconds(), report.common.Seconds(), report.check.Seconds(), total.Seconds()*5e5/float64(n), wall.Seconds(), usage.Maxrss)
	fmt.Printf("verified slots=%d ones=%d internal_tags=%d boundaries=%d modulus=257 ok=1\n", n, report.accepted, report.tagChecks, report.boundaries)
}

func runProgram(p plan, c config, verbose bool) execution {
	var report execution
	start := time.Now()
	begin := cpu()
	r := p.compile()
	afterFirst := p.firstBlock(r)
	report.constants = cpu() - begin
	a := r.common
	keys := newKeyStream(a, c.shared)
	unit := keys.units(true)
	report.setup += cpu() - begin
	report.private = int64(a.p.size()) * 16
	var data, right []uint64
	if c.private {
		data, right = privateExamples(c)
	} else if !c.product {
		data = examples(c)
	}
	rng := fresh()
	mask := randomKey()
	var y [2]memory
	var pending [2][]memory
	var servers [2]denseEvaluator
	for i := range servers {
		e := &servers[i]
		e.denseProgram = a
		e.compact = true
		e.coins = shifts(mask)
		y[i] = memory{unit[i]}
	}
	expect := make(ints, p.n)
	bit := 0
	gadgets := map[int][]crtDigit{}
	inputCount := 0
	releases := 0
	release := func() {
		var results [2]poly
		for i := range servers {
			b := cpu()
			if c.outputOnly {
				results[i] = r.releaseSlots(&servers[i], y[i], i)
			} else {
				results[i] = a.p.output(y[i][0].x, i, a.addr, servers[i].coins)
			}
			timeSpent := cpu() - b
			report.out[i] += timeSpent
			if verbose {
				fmt.Printf("release number=%d server=%d time_s=%.9f\n", releases+1, i, timeSpent.Seconds())
			}
		}
		report.accepted = 0
		b := cpu()
		for j, v := range expect {
			check((results[0][j]+results[1][j])%257 == uint64((v+257)%257), "wrong output")
			if v == 1 {
				report.accepted++
			}
		}
		report.check += cpu() - b
		releases++
	}
	for bi, count := range p.blocks {
		if bi == 1 {
			afterFirst()
		}
		for j := 0; j < count; j++ {
			pre, post := bi > 0 && j == 0, j == count-1 && !c.outputOnly
			xStage := c.private && bit%2 == 0
			before := cpu()
			var val *validator
			if c.audit {
				val = &validator{offsets: r.offsets}
			}
			d := p.bridge[bit]
			if d != 0 && gadgets[d] == nil {
				gadgets[d] = makeGadget(a.q, d)
			}
			a.gadget = gadgets[d]
			digit := c.digit(bit)
			var l level
			if pre {
				l.maps[0] = keys.linear(0, val)
				l.maps[1] = keys.linear(1, val)
			}
			var extra [2]state
			// Give each server its share of a split unit at the start of a private digit.
			// For a public query the shared unit at the preceding output
			// already has the right form, except after interpolation.
			if xStage && bit > 0 || !c.private && !c.product && pre && digit.width > 1 {
				extra = keys.units(true)
				report.private += int64(a.p.size()) * 16
			} else if digit.extra() {
				extra = unit
			}
			l.input = keys.bridge(val)
			if post {
				l.maps[2] = keys.linear(2, val)
				l.maps[3] = keys.linear(3, val)
			}

			var next [2]state
			if !c.product && !c.private {
				next = keys.units(!post)
				report.private += int64(a.p.size()) * 16
			}
			report.setup += cpu() - before
			var in ints

			if c.product {
				in = rng.small(p.n, 3)
				for h, v := range in {
					if bit == 0 {
						expect[h] = v
					} else {
						expect[h] *= v
					}
				}
			} else if !xStage {
				low := uint64(1)<<(digit.shift+digit.width) - 1
				for h, x := range data {
					threshold := c.threshold
					if c.private {
						threshold = right[h]
					}
					expect[h] = int64(boolInt(x&low < threshold&low))
				}
			}
			before = cpu()
			var ct, offset []input
			var encrypted comparisons
			if c.private {
				v := right
				if xStage {
					v = data
				}
				encrypted = r.encryptDigit(v, digit, xStage)
				inputCount += len(encrypted) * len(r.parts)
				report.encrypt += cpu() - before
			} else if c.product {
				ct = r.issue(in)
				inputCount += len(ct)
				report.encrypt += cpu() - before
			} else {
				raw := r.encryptWindow(data, digit)
				inputCount += len(raw) * len(r.parts)
				report.encrypt += cpu() - before
				before = cpu()
				ct, offset = r.query(raw, digit)
				report.common += cpu() - before
				raw.release(a.q)
			}
			for i := range servers {
				e := &servers[i]
				if val != nil {
					e.tag = val.observe(i)
				}
				old := y[i]
				trace := e.audit
				b := cpu()
				prev := e.prep
				oldSw, oldLift := e.aut, e.outer
				// Scan low bits first. If the next input bit differs
				// from t, it alone decides the comparison. Otherwise
				// retain the preceding comparison in every such lane.
				if c.private {
					if xStage {
						pending[i] = r.candidates(e, old, encrypted, extra[i], l, pre, bit == 0)
						old.drop(a.p)
						y[i] = nil
						if bit > 0 {
							a.p.drop(extra[i])
						}
					} else {
						y[i] = r.selectCandidate(e, pending[i], encrypted, l, post)
						for _, row := range pending[i] {
							row.drop(a.p)
						}
						pending[i] = nil
					}
				} else {
					if !c.product && digit.high() {
						old.offset(a.p, unit[i], false)
					}
					y[i] = r.step(e, old, ct, offset, extra[i], l, pre, post)
					old.drop(a.p)
					if !c.product {
						if digit.high() {
							y[i].offset(a.p, next[i], true)
						}
						if bit > 0 {
							a.p.drop(unit[i])
						}
						if pre && digit.width > 1 {
							a.p.drop(extra[i])
						}
					}
				}
				stepCPU := cpu() - b - (e.audit - trace)
				prep := e.prep - prev
				report.cpu[i] += stepCPU - prep
				report.prep[i] += prep
				report.check += e.audit - trace
				if verbose {
					fmt.Printf("step=%d block=%d server=%d forward=%t reset=%t switches=%d outer=%d eval_s=%.9f prep_s=%.9f\n", bit+1, bi+1, i, pre, post, e.aut-oldSw, e.outer-oldLift, (stepCPU - prep).Seconds(), prep.Seconds())
				}
				e.tag = nil
			}
			unit = next
			before = cpu()
			if val != nil {
				check(val.seen == len(val.saved) && val.seen > 0, "incomplete audit")
				report.tagChecks += val.seen
			}
			if xStage {
				r.checkCandidates(pending, keys, data, expect, digit)
				report.boundaries += len(pending[0])
			} else {
				r.verifyBoundary(y, keys.current(), expect, !post)
				report.boundaries++
			}
			report.check += cpu() - before
			comparisons{ct, offset}.release(a.q)
			encrypted.release(a.q)
			bit++
			if c.again && bit == 2 {
				check(post, "release requires bounded memory")
				release()
			}
		}
	}
	release()
	check(releases == 1+boolInt(c.again), "incomplete release")
	for i := range servers {
		y[i].drop(a.p)
		if !c.product && !c.private {
			a.p.drop(unit[i])
		}
	}
	inputs, _ := c.counts()
	check(inputCount == inputs*len(r.parts), "input count")
	report.ops = servers[0].cost
	report.public = keys.bytes()
	check(report.ops == servers[1].cost, "asymmetric operations")
	check(report.ops.aut == p.switches && report.ops.outer == p.lifts && report.ops.matrix == p.matrix &&
		report.ops.prepared == p.preparations && report.ops.DD == p.switches+2*p.products && report.ops.reset == len(p.blocks)-boolInt(c.outputOnly), "unexpected operation count")
	check(report.public == p.publicBytes(p.bodies, p.bases), "public key accounting")
	if verbose {
		report.show(p.n, time.Since(start))
	}
	return report
}

// Terminal CRT readout. The single-branch modulus divides p, so its
// evaluation coordinates are already present. With independent factors,
// lift the value shares into their own t_i and assemble the slots before
// taking one joint cut. This path returns no reusable authenticated memory.
func (r *residueProgram) releaseSlots(e *denseEvaluator, y memory, server int) poly {
	a := r.common
	if len(r.parts) == 1 {
		check(slices.Equal(a.p.mod[:len(a.t.mod)], a.t.mod), "exact slot projection")
		return e.slotOutput(y[0].x, server)
	}
	z := a.t.take()
	off := 0
	for h, s := range r.parts {
		x := e.change(newChange(a.p, s.t), y[h].x)
		copy(z[off:], x)
		off += len(x)
		s.t.put(x)
		e.inner++
	}
	check(off == len(z), "output CRT limb count")
	v := e.slotOutput(z, server)
	a.t.put(z)
	return v
}
