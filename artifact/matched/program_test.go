package main

import (
	"slices"
	"testing"
)

func TestProgramPlans(t *testing.T) {
	c := config{logN: 16, bits: 16, target: 180, threshold: 0xa5a5, engine: "auto", window: 1, shared: true}
	for _, row := range []struct {
		engine                  string
		width, branches, inputs int
		blocks                  []int
	}{
		{"dense", 1, 1, 16, []int{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}},
		{"auto", 1, 5, 16, []int{9, 7}},
		{"auto", 2, 4, 24, []int{8}},
		{"auto", 3, 3, 36, []int{6}},
		{"auto", 4, 2, 60, []int{4}},
	} {
		c.engine, c.window = row.engine, row.width
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		inputs, _ := c.counts()
		if len(p.factors) != row.branches || inputs != row.inputs || !slices.Equal(p.blocks, row.blocks) || p.confidence < 180 {
			t.Fatalf("unexpected schedule for %s window %d: %d branches, %d inputs, blocks %v, bound 2^-%d", c.engine, c.window, len(p.factors), inputs, p.blocks, p.confidence)
		}
		// Removing the block boundary should fail the arithmetic check.
		if row.width == 1 {
			a := p.profile
			a.blocks = []int{16}
			if _, err := a.bound(c); err == nil {
				t.Fatal("unsafe circuit was accepted")
			}
		}
	}
	c.target = 200
	if _, err := makePlan(c); err == nil {
		t.Fatal("unsafe error target was accepted")
	}
}

func TestProgramInputs(t *testing.T) {
	base := config{logN: 8, bits: 16, target: 180, engine: "auto", window: 1}
	for _, change := range []func(*config){
		func(c *config) { c.bits = 0 }, func(c *config) { c.bits = 65 },
		func(c *config) { c.logN = 7 }, func(c *config) { c.logN = 17 },
		func(c *config) { c.window = 0 }, func(c *config) { c.window = 5 },
		func(c *config) { c.threshold = 65536 }, func(c *config) { c.target = 0 },
		func(c *config) { c.engine = "unrecognized" },
	} {
		c := base
		change(&c)
		if _, err := makePlan(c); err == nil {
			t.Fatal("invalid configuration accepted")
		}
	}
	c := base
	c.bits, c.window, c.threshold = 64, 3, ^uint64(0)
	if d := c.digit(c.steps() - 1); d.shift != 63 || d.width != 1 || d.threshold != 1 {
		t.Fatal("last 64-bit window")
	}
	in := examples(c)
	if !slices.Contains(in, uint64(0)) || !slices.Contains(in, c.threshold) || !slices.Contains(in, c.threshold-1) {
		t.Fatal("missing endpoints")
	}
	c.logN = 16
	c.bits = 16
	all := examples(c)
	seen := make([]bool, len(all))
	for _, v := range all {
		if seen[v] {
			t.Fatal("duplicate 16-bit input")
		}
		seen[v] = true
	}
}

func TestEncryptedPrograms(t *testing.T) {
	c := config{logN: 8, bits: 8, target: 180, engine: "auto", audit: true, shared: true}
	for _, test := range []struct {
		window            int
		threshold         uint64
		shared, universal bool
	}{
		{1, 0, true, false}, {2, 1, false, true}, {3, 141, true, true},
		{4, 255, false, false}, {4, 165, true, false},
	} {
		c.window, c.threshold = test.window, test.threshold
		c.shared, c.universal = test.shared, test.universal
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		got := runProgram(p, c, false)
		if got.accepted != int(c.threshold) {
			t.Fatalf("got %d positives for x < %d", got.accepted, c.threshold)
		}
	}
	// A reset followed by a new interpolation, including a private offset.
	c.bits, c.window, c.engine, c.threshold = 4, 2, "dense", 6
	p, err := makePlan(c)
	if err != nil {
		t.Fatal(err)
	}
	if got := runProgram(p, c, false); got.accepted != 6*16 {
		t.Fatal("digit continuation")
	}
	// Signed products, odd and even log degrees, fused and reusable.
	c.bits, c.window, c.threshold, c.product = 2, 1, 0, true
	for _, mode := range []string{"dense", "auto", "blocked"} {
		c.engine = mode
		if mode == "auto" {
			c.logN = 9
		} else {
			c.logN = 8
		}
		p, err := makePlan(c)
		if err != nil {
			t.Fatal(err)
		}
		runProgram(p, c, false)
	}
}
