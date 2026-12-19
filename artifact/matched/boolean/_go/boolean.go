package main

// Additional experiment. The signed executable and its pinned source files
// stay unchanged. Every case in this suite runs from the same Go binary.

import (
	"fmt"
	"os"
	"runtime"
	"strconv"
	"strings"
	"time"
)

var booleanWidth, booleanLimbs int
var binaryKernels bool

func tensorInput(n int, t *tape) ints {
	if booleanLimbs == 0 {
		return t.small(n, 3)
	}
	return bitVector(n, t)
}

func boolCLI() bool {
	if len(os.Args) < 3 || os.Args[1] != "binary" {
		return false
	}
	runtime.GOMAXPROCS(1)
	binaryKernels = true
	aesShifts = true
	name := os.Args[2]
	fmt.Printf("binary name=%s go=%s gomaxprocs=1 shifts=aes256ctr ifma=%t distribution=uniform-bits\n", name, runtime.Version(), hasIFMA)
	if name == "bks" {
		tunedTensor = true
		runScalar()
		return true
	}
	if name == "crt" {
		tunedTensor = true
		rawCRT(os.Args[3:])
		return true
	}
	if name == "c1a" || name == "c1b" || name == "paired" || name == "c2" {
		tunedTensor = true
		check(len(os.Args) == 5 || len(os.Args) == 6, "binary c1a|c1b|paired|c2 width limbs [layout]")
		var err error
		booleanWidth, err = strconv.Atoi(os.Args[3])
		must(err)
		booleanLimbs, err = strconv.Atoi(os.Args[4])
		must(err)
		check(booleanWidth >= 32 && booleanWidth <= 60 && booleanLimbs >= 4 && booleanLimbs%2 == 0, "tensor primes")
		if len(os.Args) == 6 {
			booleanLayout, err = strconv.Atoi(os.Args[5])
			must(err)
		}
		fmt.Printf("layout index=%d\n", booleanLayout)
		if name == "c2" {
			tensorRun()
		} else {
			assignedRunBits(map[string]int{"c1a": 0, "c1b": 1, "paired": 2}[name])
		}
		return true
	}
	if strings.HasPrefix(name, "interval-") {
		runIntervalBits(name)
		return true
	}
	staged := strings.Contains(name, "-staged")
	check(len(os.Args) == 12+4*boolInt(staged), "binary MODE logN tBits pBits pCount qBits qCount forwardDigits reverseDigits schedule [pA qA pB qB]")
	x := make([]int, len(os.Args)-3)
	for i, arg := range os.Args[3:] {
		v, err := strconv.Atoi(arg)
		must(err)
		x[i] = v
	}
	runFullBits(strings.Replace(name, "-staged", "", 1), [9]int(x[:9]), x[9:])
	return true
}

func bitVector(n int, t *tape) ints {
	v := make(ints, n)
	for i := range v {
		v[i] = int64(t.word() & 1)
	}
	return v
}

// Use the shared two-pass arithmetic with a width selected for the bit
// program. The independent pre-launch certificate rejects inadmissible
// parameter choices. The command also prints every exact modulus.
func bitPlan(x [9]int, fused bool, branches int) plan {
	lg, tBits, pw, np, qw, nq, f, h, wt := x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8]
	check(lg >= 8 && lg <= 16 && 71 <= tBits && tBits <= 100 && f >= 1 && h >= 1 && f <= 5 && h <= 5 && wt >= 0 && wt <= 3, "schedule")
	check(pw <= 60 && qw <= 60 && np >= 2 && nq >= 3 && branches >= 1 && branches <= 4, "moduli")
	n := 1 << lg
	used := make(map[int]int)
	take := func(width, count int) []uint64 {
		if count == 0 {
			return nil
		}
		check(width >= 21 && width <= 60, "RNS limb width")
		off := used[width]
		used[width] += count
		return primes(width, used[width], 2*n)[off:]
	}
	per := 1
	if branches == 1 {
		per = 2
	}
	limbs := per * branches
	t := append(take(tBits/limbs, limbs-tBits%limbs), take(tBits/limbs+1, tBits%limbs)...)
	factors := make([][]uint64, branches)
	width := 0
	for i := range factors {
		factors[i] = t[i*per : (i+1)*per]
		width = max(width, productOf(factors[i]).BitLen())
	}
	pp := take(pw, np)
	qq := take(qw, nq)
	a := profile{n: n, P: pp, Q: qq, factors: factors, perLevel: true, direct: true,
		fwd: f, rev: h, revBits: (width - 2 + h) / h, firstRev: 1, blocks: []int{1, 1}, weighted: wt == 1}
	if fused {
		a.blocks = []int{2}
		a.firstRev = 0
	}
	a.groups = a.stages()
	if wt >= 2 {
		ord := ordering(lg)
		a.groups[0] = shapeCosts(ord, true, true, f, 3, 4)
		a.groups[1] = shapeCosts(ord, false, true, f, 3, 4)
		a.groups[2] = shapeCosts(ord, false, false, h, 3, 4)
		a.groups[3] = shapeCosts(ord, true, false, h, wt+2, 1)
	}
	fw := (width - 2 + f) / f
	a.groups[0].radixBits = fw
	a.groups[1].radixBits = fw
	a.groups[2].radixBits = a.revBits
	fmt.Printf("profile n=%d t=%d p=%d q=%d f=%d m=%d fw=%d rw=%d schedule=%d branches=%d\n", n, productOf(t).BitLen(), productOf(pp).BitLen(), productOf(qq).BitLen(), f, h, fw, a.revBits, wt, branches)
	fmt.Println("primes t=", t, "p=", pp, "q=", qq)
	for j, g := range a.groups {
		fmt.Printf("map index=%d baby=%d giant=%d\n", j, len(g.baby), len(g.giant))
	}
	return plan{profile: a}
}

// One sample per distinct (error scale, automorphism), with an independent
// base for every sample. Reusing a precomputed image is deterministic.
func (k *keyStream) fixedImages() level {
	type pair struct {
		last bool
		g    int
	}
	cache := make(map[pair]automorphism)
	q := k.a.q
	images := func(gs []int, last bool) edge {
		e := edge{id: 0, images: make([]automorphism, len(gs))}
		scale := k.a.ps
		if last {
			scale = k.a.ts
		}
		for j, g := range gs {
			if g == 1 {
				continue
			}
			key := pair{last, g}
			if v, ok := cache[key]; ok {
				e.images[j] = v
				continue
			}
			idx := negPerm(q.n, g)
			back := make([]int, q.n)
			for l, y := range idx {
				back[y] = l
			}
			z := q.permute(k.s, back)
			v := automorphism{idx, k.enc(z, scale)}
			q.put(z)
			cache[key] = v
			e.images[j] = v
		}
		return e
	}
	var l level
	for j, g := range k.a.maps {
		if g != nil {
			l.maps[j] = linear{images(g.baby, false), images(g.giant, j == 3)}
		}
	}
	if k.a.direct {
		k.a.pk = k.enc(nil, k.a.ps)
	}
	return l
}

func (r *residueProgram) fixedInput(x ints) []input {
	a := r.common
	t := fresh()
	q := a.q
	out := make([]input, len(r.parts))
	for j, part := range r.parts {
		w := a.h.encode(part.tq, x)
		c0 := q.encryptZero(a.pk, t, t.binomial, a.ps)
		c1 := q.encryptZero(a.pk, t, t.binomial, a.ps)
		q.add(c0.b, w)
		q.add(c1.a, w)
		q.put(w)
		out[j] = input{value: c0, tag: c1}
	}
	return out
}

func runFullBits(name string, x [9]int, sizes []int) {
	branches := 1
	for _, i := range []int{2, 3, 4} {
		if strings.HasSuffix(name, strconv.Itoa(i)) {
			branches = i
			name = strings.TrimSuffix(name, strconv.Itoa(i))
			break
		}
	}
	fixed := strings.HasPrefix(name, "fixed")
	fused := strings.HasSuffix(name, "-fused")
	chain := name == "fixed-chain" || name == "leveled-chain"
	check(name == "fixed" || name == "leveled" || name == "fixed-fused" || name == "leveled-fused" || chain, "unknown mode")
	p := bitPlan(x, fused, branches)
	start := time.Now()
	var rep execution
	b := cpu()
	r, stages := compileStages(p, sizes)
	afterFirst := make([]func(), branches)
	for i := range r.parts {
		part := *r
		part.parts = r.parts[i : i+1]
		afterFirst[i] = p.firstBlock(&part)
	}
	a := r.common
	memoryBasis := a.p
	auditProgram := *r
	if stages != nil {
		memoryBasis = stages.early[0].p
		auditCommon := *a
		auditCommon.p = memoryBasis
		auditProgram.common = &auditCommon
	}
	rep.constants = cpu() - b
	k := newKeyStream(a, !fixed)
	unitKey := memoryBasis.embed(k.secret)
	units := memoryBasis.unit(unitKey, k.coins)
	memoryBasis.put(unitKey)
	var l level
	if fixed {
		l = stages.images(k)
	}
	rep.setup = cpu() - b
	rep.private = int64(memoryBasis.size()) * 16
	rng := fresh()
	mask := randomKey()
	var ev [2]denseEvaluator
	var y [2]memory
	for i := range ev {
		ev[i] = denseEvaluator{denseProgram: a, coins: shifts(mask), compact: true}
		y[i] = memory{units[i]}
	}
	expect := make(ints, p.n)
	steps := 2 + boolInt(chain)
	for j := 0; j < steps; j++ {
		pre, post := j != 0 && !fused, j != 0 || !fused
		in := bitVector(p.n, rng)
		for i, v := range in {
			if j == 0 {
				expect[i] = v
			} else {
				expect[i] *= v
			}
		}
		val := validator{offsets: r.offsets}
		k.observeSecret(&val, k.secret)
		if !fixed {
			b = cpu()
			l = stages.generate(k, pre, post, &val)
			rep.setup += cpu() - b
		}
		b = cpu()
		var ct []input
		if fixed {
			ct = r.fixedInput(in)
		} else {
			ct = r.issue(in)
		}
		rep.encrypt += cpu() - b
		for i := range ev {
			e := &ev[i]
			e.tag = val.observe(i)
			old, checkBefore, ops := y[i], e.audit, e.cost
			b = cpu()
			if stages == nil {
				y[i] = r.step(e, old, ct, nil, state{}, l, pre, post)
			} else {
				y[i] = stages.evaluate(e, old[0], ct[0], l, pre)
			}
			dt := cpu() - b - (e.audit - checkBefore)
			old.drop(memoryBasis)
			rep.cpu[i] += dt
			rep.check += e.audit - checkBefore
			e.tag = nil
			fmt.Printf("step=%d server=%d forward=%t reset=%t dd=%d switches=%d outer=%d public_components=%d eval_s=%.9f\n", j+1, i, pre, post, e.DD-ops.DD, e.aut-ops.aut, e.outer-ops.outer, 2*(e.matrix-ops.matrix), dt.Seconds())
		}
		b = cpu()
		check(val.seen == len(val.saved) && val.seen > 0, "tag count")
		rep.tagChecks += val.seen
		auditProgram.verifyBoundary(y, memoryBasis.embed(k.secret), expect, !post)
		rep.boundaries++
		rep.check += cpu() - b
		for _, v := range ct {
			a.q.dropInput(v)
		}
		if j == 0 {
			for _, restore := range afterFirst {
				restore()
			}
		}
		if j > 0 {
			var out [2]poly
			for i := range ev {
				b = cpu()
				out[i] = memoryBasis.output(y[i][0].x, i, a.addr, ev[i].coins)
				d := cpu() - b
				rep.out[i] += d
				fmt.Printf("release number=%d server=%d time_s=%.9f\n", j, i, d.Seconds())
			}
			b = cpu()
			rep.accepted = 0
			for h, v := range expect {
				check((out[0][h]+out[1][h])%binaryOutput == uint64(v), "released bit")
				rep.accepted += int(v)
			}
			rep.check += cpu() - b
		}
	}
	rep.ops = ev[0].cost
	var pairs int
	rep.public, pairs = stages.size(k)
	check(rep.ops == ev[1].cost && rep.ops.reset == steps-boolInt(fused) && rep.ops.DD == rep.ops.aut+2*steps*branches, "both servers' work")
	fmt.Printf("material inputs_B=%d public_pairs=%d levels=%d\n", 32*a.q.size()*steps*branches, pairs, steps)
	rep.show(p.n, time.Since(start))
}
