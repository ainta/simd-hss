package main

// Supplementary controls. Run the normal and the client-specialized Tensor
// paths from a single test executable. Nothing here enters the main binary.
import (
	"fmt"
	"os"
	"runtime"
	"testing"
)

func TestMain(m *testing.M) {
	if len(os.Args) == 3 {
		for mode, name := range []string{"ab", "ba", "paired"} {
			if os.Args[1] == name {
				if os.Args[2] == "tuned" {
					main()
					return
				}
				if os.Args[2] == "assigned" {
					runtime.GOMAXPROCS(1)
					aesShifts, tunedTensor = true, true
					fmt.Printf("backend go=%s gomaxprocs=1 shifts=aes256ctr ifma=%t tuned=true assigned=true\n", runtime.Version(), hasIFMA)
					assignedRun(mode)
					return
				}
			}
		}
	}
	os.Exit(m.Run())
}

// When y will only be loaded, the client can encrypt the actual memory
// embedding of y. It needs no connector for that wire. A BKS product by
// an authenticated scalar 1 then suffices. We give each typed experiment
// just the trace keys it uses. Paired memory still needs both directions.
func (a *traceProgram) assignedSetup(v *validator, mode int) [2]state {
	t := fresh()
	sk, makeKey := a.commonKeys(v, t)
	for j, f := range a.axes {
		if !chosen(j, mode) {
			continue
		}
		g := []int{1, 1}
		key := func(z int) automorphism { g[j] = z; return makeKey(g) }
		a.rotations[j] = append(a.rotations[j], []automorphism{key(f.m - 1)})
		for step := 1; step < f.n/2; step *= f.p {
			row := []automorphism{key(f.power(step))}
			if j == 1 {
				row = append(row, key(f.power(2*step)))
			}
			a.rotations[j] = append(a.rotations[j], row)
		}
	}
	check(a.publicPairs == []int{9, 10, 18}[mode], "assigned keys")
	return a.q.unit(sk, t)
}

func (a *traceProgram) assignedServer(e *tensorEvaluator, who, mode int, one state, cx, cy connectors) result {
	start := cpu()
	var y, z memories
	var out result
	out.load = e.measure(func() {
		for j := range y {
			if chosen(j, mode) {
				y[j] = e.base(one, cy[j])
			}
		}
	})
	for j := range y {
		if chosen(j, mode) {
			e.saveValue(a.q, y[j])
		}
	}
	out.mult = e.measure(func() {
		for j := range z {
			if chosen(1-j, mode) {
				z[j] = a.path(e, 1-j, y[1-j], cx[1-j])
			}
		}
	})
	for j := range z {
		if chosen(1-j, mode) {
			e.saveValue(a.q, z[j])
			a.q.drop(y[1-j])
		}
	}
	kind := 0
	if mode == 0 {
		kind = 1
	}
	begin := cpu()
	out.output = a.q.output(z[kind].x, who, a.addresses[kind], e.releaseCoins())
	out.release = cpu() - begin
	for j := range z {
		if chosen(1-j, mode) {
			a.q.drop(z[j])
		}
	}
	out.audit, out.total = e.audit, cpu()-start
	check(out.load.aut == 0 && out.load.DD == []int{2, 2, 4}[mode], "assigned load")
	check(out.mult.aut == []int{8, 9, 17}[mode] && out.mult.DD == []int{10, 11, 21}[mode], "assigned product")
	return out
}

func assignedRun(mode int) {
	const slots = 162
	start := cpu()
	a := makeTrace()
	constants := cpu() - start
	var val validator
	start = cpu()
	units := a.assignedSetup(&val, mode)
	setup := cpu() - start
	t := fresh()
	x, y := t.small(slots, 3), t.small(slots, 3)
	z := make(ints, slots)
	for j := range z {
		z[j] = x[j] * y[j]
	}
	var cx, cy connectors
	start = cpu()
	pairs := 0
	for j := range cx {
		if chosen(j, mode) {
			cx[j] = a.encryptPolynomial(a.connector(j, x))
			cy[j] = a.encryptPolynomial(a.memory(j, y))
			pairs += 2
		}
	}
	enc := cpu() - start
	printHeader([]string{"ab", "ba", "paired"}[mode], a.q.n, slots, nil, a.p, a.q, constants, setup, enc, a.publicPairs, pairs)
	var expected []ints
	for j := range cy {
		if chosen(j, mode) {
			expected = append(expected, a.memory(j, y))
		}
	}
	for j := range cx {
		if chosen(1-j, mode) {
			expected = append(expected, a.memory(j, z))
		}
	}
	var res [2]result
	var audit vectorCheck
	key := randomKey()
	for i := range res {
		e := tensorEvaluator{tensorProgram: a.tensorProgram, coins: shifts(key)}
		e.tag = val.observe(i)
		e.vector = audit.observe(i, expected...)
		res[i] = a.assignedServer(&e, i, mode, units[i], cx, cy)
		res[i].report(i)
		fmt.Printf("rounding server=%d extra_shifts=%d\n", i, e.exceptional)
	}
	val.verify(res[0], res[1], x, y)
	printCheck(&val, &audit, slots)
}

func TestAssignedLoad(t *testing.T) {
	if testing.Short() {
		t.Skip("full Tensor dimensions")
	}
	oldAES, oldTuned := aesShifts, tunedTensor
	defer func() { aesShifts, tunedTensor = oldAES, oldTuned }()
	aesShifts, tunedTensor = true, true
	for i := 0; i < 3; i++ {
		assignedRun(i)
	}
}
