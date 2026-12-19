package main

import (
	"math/big"
	"slices"
	"testing"
)

func TestSplitFour(t *testing.T) {
	const n = 256
	rng := stream(seed{15})
	for _, width := range []int{52, 54, 55, 60} {
		src := newBasis(n, primes(width, 4, 2*n), nil)
		dst := newBasis(n, append(primes(38, 1, 2*n), primes(59, 3, 2*n)...), nil)
		x := src.uniform(rng)
		list := []*big.Int{big.NewInt(0), big.NewInt(1), big.NewInt(-1), src.half, plusInt(src.half, bigU(1)), new(big.Int).Neg(src.half)}
		for k, m := range src.mod {
			for j, val := range list {
				x[k*n+j] = modU(val, m)
			}
		}
		for _, w := range []int{32, 55, 64, 73, 110, 127} {
			count := (src.M.BitLen() + w - 1) / w
			a, b := make([]poly, count), make([]poly, count)
			for i := range a {
				a[i] = dst.take()
				b[i] = dst.take()
			}
			split4(src, dst, x, w, a)
			splitGeneral(src, dst, x, true, w, b)
			for i := range a {
				exact(t, a[i], b[i])
			}
		}
	}
}

// Include partial tiles, common limbs, bases with 128 primes, and both
// sides of the centered cut. The reference uses big.Int for every entry.
func TestTiledCRT(t *testing.T) {
	rng := stream(seed{0x57})
	for _, L := range []int{1, 4, 5, 14, 29, 32, 33, 64, 128} {
		src := newBasis(35, primes(60, L, 2<<16), nil)
		out := append(primes(54, 6, 2<<16), src.mod[0])
		dst := newBasis(35, append(out, primes(59, 9, 2<<16)...), nil)
		x := src.uniform(rng)
		for i, m := range src.mod {
			for j := -2; j <= 2; j++ {
				x[i*35+j+2] = modU(plusInt(src.half, big.NewInt(int64(j))), m)
			}
		}
		y := newChange(src, dst).coeffs(x)
		var s composer
		for j := 0; j < 35; j++ {
			w := src.compose(x, j, true, &s)
			for i, m := range dst.mod {
				if modU(w, m) != y[i*35+j] {
					t.Fatalf("CRT size %d at %d,%d", L, j, i)
				}
			}
		}
	}
}

// Check both public-key coordinates against the exact phase in R_p.
// Reading a secret is confined to the external test and the dealer.
func TestInputCoordinates(t *testing.T) {
	for _, mode := range []string{"level", "direct", "universal"} {
		c := config{logN: 8, bits: 2, window: 1, product: true, engine: "auto", shared: true, target: 180, direct: mode == "direct", universal: mode == "universal"}
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		r := p.compile()
		a := r.common
		keys := newKeyStream(a, true)
		source := a.q.copy(keys.s)
		if !c.direct {
			a.gadget = makeGadget(a.q, p.bridge[0])
		}
		k := keys.bridge(nil)
		current := keys.current()
		data := fresh().small(a.p.n, 3)
		enc := r.issue(data)
		for j, s := range r.parts {
			w := enc[j]
			if !c.direct {
				w = s.prepare(k, w.value)
			}
			honest := s.h.encode(s.tq, data)
			value := a.qp.lift(honest, nil)
			tag := a.p.mul(value, current)
			for i, coord := range []cipher{w.value, w.tag} {
				t1 := a.q.mul(source, coord.a)
				a.q.add(t1, coord.b)
				got := a.qp.lift(t1, nil)
				expected := []poly{value, tag}[i]
				if !slices.Equal(got, expected) {
					t.Fatalf("%s coordinate %d", mode, i)
				}
			}
		}
	}
}

func TestPrivateComparison(t *testing.T) {
	for _, test := range []struct {
		bits, width       int
		direct, universal bool
	}{
		{4, 1, false, true}, {4, 2, true, false}, {4, 3, false, false}, {4, 4, true, false}, {7, 3, true, false}, {8, 2, false, false},
	} {
		c := config{logN: 8, bits: test.bits, window: test.width, private: true, direct: test.direct, universal: test.universal, engine: "auto", target: 180, audit: true, shared: true}
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		got := runProgram(p, c, false)
		// Four bits per operand exhaust all 256 possible pairs.
		if test.bits == 4 && got.accepted != 120 {
			t.Fatal("private comparison count")
		}
		for _, size := range p.blocks {
			if size%2 != 0 {
				t.Fatal("private window split")
			}
		}
	}
	// Mid-computation reset and new interpolation on the encrypted carry.
	c := config{logN: 8, bits: 4, window: 2, private: true, engine: "blocked", target: 180, shared: true, audit: true}
	a := profileFor(c, 3)
	a.blocks = []int{2, 2}
	e, err := a.bound(c)
	if err != nil {
		t.Fatal(err)
	}
	if runProgram(plan{a, e, "blocked"}, c, false).accepted != 120 {
		t.Fatal("private continuation")
	}
}

func TestProgramContinuation(t *testing.T) {
	for _, mode := range []string{"auto", "dense", "blocked"} {
		c := config{logN: 8, bits: 2, window: 1, product: true, again: true, direct: mode != "auto", engine: mode, target: 180, shared: true, audit: true}
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		if runProgram(p, c, false).boundaries != 3 {
			t.Fatal("incomplete product continuation")
		}
	}
	for _, threshold := range []uint64{0, 1, 16, 63, 107, 240, 254, 255} {
		c := config{logN: 8, bits: 8, window: 4, threshold: threshold, engine: "auto", direct: true, target: 180, shared: true, audit: true}
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		if got := runProgram(p, c, false).accepted; got != int(threshold) {
			t.Fatalf("direct comparison %d", threshold)
		}
	}
}

func TestLogReference(t *testing.T) {
	for _, x := range []struct{ lg, switches int }{{4, 1212}, {10, 3732}, {13, 4916}, {16, 6252}} {
		calls, bound := logCounts(x.lg)
		if calls > bound || x.switches > 0 && calls != x.switches {
			t.Fatal("switch count")
		}
	}
	if testing.Short() {
		return
	}
	logRun(4, false)
	logRun(5, false)
}

func TestFloorBits(t *testing.T) {
	for i := 0; i <= 200; i++ {
		d := power2(i)
		if floorBits(bigU(1), d) != i || floorBits(bigU(3), mulInt(d, 3)) != i {
			t.Fatal("threshold rounding")
		}
		if i > 0 && floorBits(bigU(1), new(big.Int).Sub(d, bigU(1))) != i-1 {
			t.Fatal("one unit below threshold")
		}
	}
}

func TestQueryIndependentSchedule(t *testing.T) {
	c := config{logN: 16, bits: 16, window: 4, engine: "auto", target: 180, shared: true}
	p, err := makePlan(c)
	if err != nil {
		t.Fatal(err)
	}
	for _, x := range []uint64{0xffff, 0x1111, 0x1234, 0xa5a5, 0xf00f} {
		c.threshold = x
		next, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		if p.bodies != next.bodies || p.bases != next.bases || p.name != next.name ||
			!slices.Equal(p.joint(), next.joint()) || !slices.Equal(p.blocks, next.blocks) ||
			!slices.Equal(p.bridge, next.bridge) || !slices.Equal(p.P, next.P) {
			t.Fatal("public query changed setup or client layout")
		}
	}
}

func TestTunedTensorKernels(t *testing.T) {
	if !hasIFMA {
		t.Skip("IFMA unavailable")
	}
	axes := kimAxes()
	n, m := space(axes)
	q := newBasis(n, primes(54, 1, 2*m), tensor(axes))
	rng := stream(seed{24})
	e := tensorEvaluator{tensorProgram: &tensorProgram{q: q}}
	for _, a := range axes {
		p := makeProjector(a, q)
		p.prepare(q)
		if p.tile == 0 {
			t.Fatal("missing wide projector")
		}
		in := make([]state, a.baby)
		for i := range in {
			in[i] = state{q.uniform(rng), q.uniform(rng)}
		}
		for _, row := range p.blocks {
			v := e.applyProjectorRow(p, row, in)
			s := q.empty()
			for _, w := range row {
				e.accAxis(s, in[w.baby], w.data, p.axis)
			}
			exact(t, v.x, s.x)
			exact(t, v.tag, s.tag)
			q.drop(s)
			q.drop(v)
		}
	}
}

func TestTerminalReduction(t *testing.T) {
	for _, c := range []config{
		{product: true, direct: true, engine: "single", bits: 3, window: 1},
		{product: true, universal: true, engine: "auto", bits: 3, window: 1},
		{private: true, direct: true, engine: "blocked", bits: 4, window: 2},
		{engine: "blocked", bits: 8, window: 4, threshold: 254},
	} {
		c.logN, c.target, c.outputOnly, c.shared, c.audit = 8, 180, true, true, true
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		if p.switches != 0 || len(p.blocks) != 1 {
			t.Fatal("terminal layout")
		}
		r := runProgram(p, c, false)
		if r.ops.reset != 0 || c.private && r.accepted != 120 || !c.private && !c.product && r.accepted != int(c.threshold) {
			t.Fatal("terminal output")
		}
	}
}
