package main

import (
	"errors"
	"flag"
	"fmt"
	"runtime"
	"slices"
	"time"
)

// This command runs the fixed-key, logarithmic-switch construction.
// It deliberately uses the large moduli of the direct height calculation.
// Small N is useful for testing the identities, not for deployment.
func logCLI(command string, args []string) error {
	flags := flag.NewFlagSet(command, flag.ContinueOnError)
	lg := flags.Int("logN", 5, "log2 degree for the reference construction (4..16)")
	counts := flags.Bool("counts", false, "print the analytic counts only")
	if err := flags.Parse(args); err != nil {
		if errors.Is(err, flag.ErrHelp) {
			return nil
		}
		return err
	}
	if flags.NArg() != 0 || *lg < 4 || *lg > 16 {
		return fmt.Errorf("log expects -logN 4..16 and optional -counts")
	}
	terms, limit := logCounts(*lg)
	fmt.Printf("log n=%d switches_per_instruction=%d upper=%d products=1 dense=26 resets=1\n", 1<<*lg, terms, limit)
	if *counts {
		return nil
	}
	aesShifts = true
	fmt.Printf("backend go=%s gomaxprocs=%d shifts=aes256ctr ifma=%t\n", runtime.Version(), runtime.GOMAXPROCS(0), hasIFMA)
	logRun(*lg, true)
	return nil
}

func compileLog(lg int) *logProgram {
	n := 1 << lg
	t := primes(55, 4, 2<<16)
	p := &logProgram{n: n, t: newBasis(n, t, neg(n)),
		p:    newBasis(n, append(slices.Clone(t), primes(59, 60, 2<<16)...), neg(n)),
		q:    newBasis(n, primes(60, 128, 2<<16), neg(n)),
		keys: make(map[imageID]cipher), inv: make(map[int]poly), public: make(map[phase][]poly)}
	p.pq, p.qp = newChange(p.p, p.q), newChange(p.q, p.p)
	p.tp, p.tq = newChange(p.t, p.p), newChange(p.t, p.q)
	p.ps = p.q.scalars(p.p.M)
	compiler := &logEvaluator{logProgram: p, collect: true}
	compiler.instruction(state{}, input{})
	terms, _ := logCounts(lg)
	check(compiler.switches == terms && compiler.dense == 26 && compiler.products == 1, "log compilation counts")
	check(p.certificate(terms) >= 180, "log program arithmetic bound")
	return p
}

// Only the caller keeps the audit secret. Neither the client encryption
// procedure nor either evaluator needs it. Distinct images get fresh samples.
func (p *logProgram) setup() (shares [2]state, audit poly) {
	rng := fresh()
	s := rng.small(p.n, 1)
	k := p.q.embed(s)
	p.pk = p.q.key(k, nil, rng, rng.binomial, p.ps)
	for id := range p.keys {
		msg := p.q.embed(id.mapping(p.n).secret(s))
		p.keys[id] = p.q.key(k, msg, rng, rng.binomial, p.ps)
		p.q.put(msg)
	}
	p.q.put(k)
	audit = p.p.embed(s)
	ones := make(ints, p.n)
	for i := range ones {
		ones[i] = 1
	}
	unit := p.p.embed(ones)
	shares = p.p.shareUnit(audit, unit, rng)
	p.p.put(unit)
	for _, s := range shares {
		p.p.inverse(s.x)
		p.p.inverse(s.tag)
	}
	return
}

func (p *logProgram) encrypt(x ints) input {
	u := p.t.take()
	for k, f := range p.t.f {
		for j, v := range x {
			u[k*p.n+reversed(j, p.n)] = f.mont(f.signed(v))
		}
	}
	w := p.tq.lift(u, nil)
	p.t.put(u)
	rng := fresh()
	a := p.q.encryptZero(p.pk, rng, rng.binomial, p.ps)
	b := p.q.encryptZero(p.pk, rng, rng.binomial, p.ps)
	p.q.add(a.b, w)
	p.q.add(b.a, w)
	p.q.put(w)
	return input{a, b}
}

func (p *logProgram) verify(a, b state, s poly, want ints) {
	x, tag := p.p.copy(b.x), p.p.copy(b.tag)
	p.p.sub(x, a.x)
	p.p.sub(tag, a.tag)
	for k, f := range p.p.f {
		for i, v := range want {
			check(x[k*p.n+i] == f.signed(v), "log coefficient mismatch")
		}
	}
	p.p.forward(x)
	p.p.forward(tag)
	prod := p.p.mul(x, s)
	check(slices.Equal(prod, tag), "log tag mismatch")
	p.p.put(x)
	p.p.put(tag)
	p.p.put(prod)
}

func logRun(lg int, verbose bool) {
	var r execution
	start := time.Now()
	begin := cpu()
	p := compileLog(lg)
	r.constants = cpu() - begin
	unit, s := p.setup()
	r.setup = cpu() - begin
	terms, _ := logCounts(lg)
	n := p.n
	r.public = int64(len(p.keys)+1) * 16 * int64(p.q.size())
	r.private = int64(p.p.size()) * 16
	if verbose {
		fmt.Printf("config scheme=log n=%d slots=%d t=%d p=%d q=%d images=%d input_bytes_per_slot=%d certified_bits=%d\n", n, n, p.t.M.BitLen(), p.p.M.BitLen(), p.q.M.BitLen(), len(p.keys), 64*len(p.q.f), p.certificate(terms))
	}
	rng := fresh()
	x, y := rng.small(n, 3), rng.small(n, 3)
	want := make(ints, n)
	idx := make([]int, n)
	for i := range want {
		want[i] = x[i] * y[i]
		idx[i] = i
	}
	begin = cpu()
	cx, cy := p.encrypt(x), p.encrypt(y)
	r.encrypt = cpu() - begin
	key := randomKey()
	var load, output [2]state
	var shares [2]poly
	for i := 0; i < 2; i++ {
		e := &logEvaluator{logProgram: p, coins: shifts(key)}
		begin = cpu()
		load[i] = e.instruction(unit[i], cy)
		tick := cpu()
		output[i] = e.instruction(load[i], cx)
		end := cpu()
		r.cpu[i] = end - begin
		v := p.p.copy(output[i].x)
		p.p.forward(v)
		shares[i] = p.p.output(v, i, idx, e.coins)
		p.p.put(v)
		r.out[i] = cpu() - end
		check(e.switches == 2*terms && e.products == 2 && e.dense == 52 && e.resets == 2, "log operation count")
		r.ops = cost{DD: e.switches + 2*e.products, aut: e.switches, outer: e.outer, inner: e.inner, matrix: e.dense, reset: e.resets}
		if verbose {
			fmt.Printf("reference server=%d load_s=%.9f product_s=%.9f\n", i, (tick - begin).Seconds(), (end - tick).Seconds())
		}
	}
	begin = cpu()
	p.verify(load[0], load[1], s, y)
	p.verify(output[0], output[1], s, want)
	r.boundaries = 2
	for i, v := range want {
		check((shares[0][i]+shares[1][i])%257 == uint64(v+257)%257, "log released value")
		if v == 1 {
			r.accepted++
		}
	}
	r.check = cpu() - begin
	if verbose {
		r.show(n, time.Since(start))
	}
}
