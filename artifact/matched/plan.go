package main

import (
	"fmt"
	"math"
	"math/big"
)

// A block starts with bounded memory (or the unit at a load), carries
// several products in the split basis, and ends in bounded memory again.
// There is one copy per CRT factor until the common lift at each boundary.
type config struct {
	logN, bits, target, window int
	engine                     string
	threshold                  uint64
	product, audit, shared     bool
	universal, private, direct bool
	again, minSwitches         bool
	outputOnly                 bool
}

type profile struct {
	n                           int
	P, Q                        []uint64
	factors                     [][]uint64
	fwd, rev, revBits, firstRev int
	blocks                      []int
	groups                      [4]shape
	perLevel, direct            bool
	outputOnly                  bool
	weighted                    bool
	options                     []bridgeOption
}

type bridgeOption struct {
	digits int
	sum    *big.Int
}

type estimate struct {
	confidence, preparations                         int
	bridge                                           []int
	negLog                                           float64
	bodies, bases, switches, lifts, products, matrix int
}

type plan struct {
	profile
	estimate
	name string
}

func (a profile) publicBytes(bodies, bases int) int64 {
	return int64(2*boolInt(!a.perLevel)+bodies+bases) * int64(a.n*len(a.Q)) * 8
}
func (a profile) joint() []uint64 {
	var t []uint64
	for _, f := range a.factors {
		t = append(t, f...)
	}
	return t
}

func (a profile) stages() [4]shape {
	lg := bitsOfPower(a.n)
	h := order{n: a.n, b: 1 << ((lg + 1) / 2), c: 1 << (lg / 2)}
	g := [4]shape{
		makeShapeWidth(h, true, true, a.fwd),
		makeShapeWidth(h, false, true, a.fwd),
		makeShapeWidth(h, false, false, a.rev),
		makeShapeWidth(h, true, false, a.rev),
	}
	if a.weighted {
		g[0] = shapeCosts(h, true, true, a.fwd, 3, 5)
		g[1] = shapeCosts(h, false, true, a.fwd, 3, 5)
		g[2] = shapeCosts(h, false, false, a.rev, 3, 5)
		g[3] = shapeCosts(h, true, false, a.rev, 5, 2)
	}
	g[2].radixBits = a.revBits
	return g
}

func (a profile) reverseAt(i int) (int, int) {
	if i == 0 && a.firstRev > 0 {
		return a.firstRev, (219 + a.firstRev - 1) / a.firstRev
	}
	return a.rev, a.revBits
}

func bitsOfPower(n int) int {
	k := 0
	for 1<<k < n {
		k++
	}
	check(1<<k == n, "power of two")
	return k
}

func productOf(mod []uint64) *big.Int {
	z := big.NewInt(1)
	for _, m := range mod {
		z.Mul(z, bigU(m))
	}
	return z
}

func mulInt(x *big.Int, v ...int) *big.Int {
	z := new(big.Int).Set(x)
	for _, k := range v {
		z.Mul(z, big.NewInt(int64(k)))
	}
	return z
}
func times(x, y *big.Int) *big.Int   { return new(big.Int).Mul(x, y) }
func plusInt(x, y *big.Int) *big.Int { return new(big.Int).Add(x, y) }
func power2(k int) *big.Int          { return new(big.Int).Lsh(big.NewInt(1), uint(k)) }

// Largest k >= 0 with 2^k * num <= denom, or zero for a vacuous bound.
func floorBits(num, denom *big.Int) int {
	check(num.Sign() > 0 && denom.Sign() > 0, "positive error ratio")
	if num.Cmp(denom) >= 0 {
		return 0
	}
	k := denom.BitLen() - num.BitLen()
	if new(big.Int).Lsh(num, uint(k)).Cmp(denom) > 0 {
		k--
	}
	return k
}

// Bound the whole fixed program, including every branch, the common
// reset and the final release. Keep integer numerators until the final
// rational comparison. The printed exponent is rounded towards zero.
func (a profile) bound(c config) (estimate, error) {
	var s estimate
	n, nf := a.n, len(a.factors)
	P, Q, T := productOf(a.P), productOf(a.Q), productOf(a.joint())
	if new(big.Int).GCD(nil, nil, P, Q).Cmp(big.NewInt(1)) != 0 || new(big.Int).GCD(nil, nil, T, Q).Cmp(big.NewInt(1)) != 0 {
		return s, fmt.Errorf("nonunit error scale")
	}
	steps := c.steps()
	baseCharges := make([]big.Int, steps)
	lg := bitsOfPower(n)
	b, cols := 1<<((lg+1)/2), 1<<(lg/2)
	sh := a.groups
	I, J, K, L := len(sh[0].baby), len(sh[0].giant), len(sh[1].baby), len(sh[1].giant)
	U, G, V, H := len(sh[2].baby), len(sh[2].giant), len(sh[3].baby), len(sh[3].giant)
	one := big.NewInt(1)
	fs := plusInt(one, mulInt(P, 21))
	ft := plusInt(one, mulInt(T, 21))
	r := a.fwd
	sw, inner, outer, reset := new(big.Int), new(big.Int), new(big.Int), new(big.Int)
	// sw counts heights in ordinary switches. The bound for a fused sum
	// equals the sum of its per-rotation bounds by the triangle inequality.
	charge := func(h *big.Int, count int) { sw.Add(sw, mulInt(h, count)) }
	release := 1
	for _, factor := range a.factors {
		half := new(big.Int).Rsh(productOf(factor), 1)
		w := plusInt(half, one) // public complement of an encrypted input
		// The public query may subtract two encrypted predicates.
		// Bound every threshold, including threshold digits at the edges.
		extent := mulInt(plusInt(w, mulInt(P, 2*n+1, 21)), n)
		if a.direct {
			// Client sends Z+(W,0), Z'+W K_s(s'). In the second
			// phase, W also multiplies the edge encryption error.
			extent = plusInt(mulInt(w, n), mulInt(P, 2*n+1, 21))
			extent.Add(extent, mulInt(times(P, w), n, 21))
		}
		B := half
		if r > 1 {
			B = power2(firstBits)
		}
		if r > 1 && half.BitLen() > firstBits*r {
			return s, fmt.Errorf("digit capacity")
		}
		idx := 0
		for bi, length := range a.blocks {
			m, wrev := a.reverseAt(bi)
			A := half
			if m > 1 {
				A = power2(wrev)
				if half.BitLen() > m*wrev {
					return s, fmt.Errorf("reverse digit capacity")
				}
			}
			if length <= 0 || c.private && length%2 != 0 {
				return s, fmt.Errorf("invalid block size")
			}
			left := one
			if idx > 0 {
				source := one
				if c.product {
					source = big.NewInt(3)
					if idx == 2 {
						source = big.NewInt(9)
					}
				}
				charge(source, I)
				charge(mulInt(times(B, source), I, n), r*J)
				lo := mulInt(times(B, source), b, n)
				charge(lo, r*K)
				charge(mulInt(times(half, lo), r, K, cols), L)
				left = mulInt(times(half, lo), r, 2, cols-1, cols)
			}
			for j := 0; j < length; j++ {
				if j > 0 && !c.product && !c.private {
					left = plusInt(left, one)
				} // 1 - state in the split ring
				if idx >= steps {
					return s, fmt.Errorf("too many steps")
				}
				bound, norm := w, 1
				if c.private {
					// X forms V_k = (1-b)[x<k] + b[x<=k]. Y selects it
					// with an encrypted indicator. Charge all component
					// products even when several share an inner lift.
					_, _, rows := c.work(idx)
					if idx%2 == 0 {
						if idx > 0 {
							left = plusInt(mulInt(left, 2), one)
						}
						bound = w
					} else {
						// One linear combination before the outer cut.
						rows, _, _ = c.work(idx)
						bound = mulInt(w, rows)
					}
					total := mulInt(left, rows)
					inner.Add(inner, mulInt(total, 2, n+n*n))
					outer.Add(outer, mulInt(times(extent, total), 2, n, n))
					baseCharges[idx].Add(&baseCharges[idx], mulInt(times(P, total), 4, n, n, n, 21))
					if idx == 0 {
						left = w
					} else {
						left = mulInt(times(bound, left), n)
					}
					idx++
					continue
				}
				if idx > 0 && c.digit(idx).width > 1 {
					left = plusInt(left, one) // optional unit times the private offset
					norm = 2
					bound = mulInt(w, norm)
				}
				inner.Add(inner, mulInt(left, 2, n+n*n))
				outer.Add(outer, mulInt(times(extent, left), norm, 2, n, n))
				// The remaining charge is this coefficient times sum_j floor(Q_j/2).
				baseCharges[idx].Add(&baseCharges[idx], mulInt(times(P, left), 4, n, n, n, 21))
				if idx == 0 {
					left = w
				} else {
					left = mulInt(times(bound, left), n)
				}
				idx++
			}
			z := left
			if a.outputOnly {
				if len(a.blocks) != 1 {
					return s, fmt.Errorf("output-only evaluation has one block")
				}
				if nf > 1 {
					// p is independent of the auxiliary factors. Only
					// the value component needs a final centered lift.
					inner.Add(inner, mulInt(z, n))
				}
				continue
			}
			charge(z, U)
			charge(mulInt(times(A, z), U, cols), m*G)
			lo := mulInt(times(A, z), 2, cols-1, cols)
			charge(lo, m*V)
			inner.Add(inner, mulInt(lo, m, V, n+n*n))
			// The final numerator is formed under Q with t-scaled keys.
			block := mulInt(times(half, times(half, z)), H, V, n, 2, cols-1, cols)
			outer.Add(outer, times(block, plusInt(big.NewInt(int64(n)), mulInt(ft, n, n))))
		}
		if idx != steps {
			return s, fmt.Errorf("wrong number of steps")
		}
	}
	inner.Add(inner, mulInt(sw, n+n*n))
	outer.Add(outer, mulInt(times(fs, sw), n, n))
	if c.product {
		release = 9
		reset.SetInt64(9)
		if a.blocks[0] == 1 {
			reset.Add(reset, big.NewInt(3))
		}
		if c.again {
			if a.blocks[len(a.blocks)-1] != 1 {
				return s, fmt.Errorf("missing intermediate release")
			}
			release += 27
			reset.Add(reset, big.NewInt(27))
		}
	} else {
		reset.SetInt64(int64(len(a.blocks)))
	}
	if a.outputOnly {
		reset.SetInt64(int64(n * release))
	} else {
		reset = mulInt(reset, n+n*n)
		inner.Add(inner, big.NewInt(int64(n*release)))
	}
	// Numerators share a common denominator P Q T. The fixed cost
	// excludes the digit-dependent part of the input phase. Allocate
	// an equal fraction of the remaining budget to each instruction.
	PT := times(P, T)
	denom := times(PT, Q)
	num := plusInt(times(inner, times(Q, T)), times(outer, PT))
	num.Add(num, times(reset, times(P, Q)))
	budget := new(big.Int).Rsh(denom, uint(c.target))
	if num.Cmp(budget) >= 0 {
		return s, fmt.Errorf("fixed costs exceed 2^-%d", c.target)
	}
	allowance := new(big.Int).Sub(budget, num)
	allowance.Quo(allowance, mulInt(PT, steps))
	s.bridge = make([]int, steps)
	for i := 0; i < steps; i++ {
		if a.direct {
			continue
		}
		for _, opt := range a.options {
			charge := times(opt.sum, &baseCharges[i])
			if charge.Cmp(allowance) <= 0 {
				s.bridge[i] = opt.digits
				num.Add(num, times(charge, PT))
				break
			}
		}
		if s.bridge[i] == 0 {
			return s, fmt.Errorf("no admissible bridge at step %d", i+1)
		}
	}
	if num.Cmp(budget) > 0 {
		return s, fmt.Errorf("whole-program arithmetic error exceeds 2^-%d", c.target)
	}
	s.confidence = floorBits(num, denom)
	// A sum over base decryptions already contains 2*N^2 times the
	// phase bound at each step, so this also implies 2*F_b < Q.
	if mulInt(fs, 2).Cmp(Q) >= 0 || mulInt(ft, 2).Cmp(Q) >= 0 {
		return s, fmt.Errorf("switch phase too large")
	}
	v, _ := new(big.Rat).SetFrac(num, denom).Float64()
	s.negLog = -math.Log2(v)
	pre, post := len(a.blocks)-1, len(a.blocks)
	if a.outputOnly {
		post = 0
	}
	extra := boolInt(a.perLevel && !a.direct)
	s.bodies = pre*(I+J+K+L) + post*(U+G+V+H)
	s.bases = max(U+extra, G, V, H)
	if a.outputOnly {
		s.bases = 0
	}
	index := 0
	for _, length := range a.blocks {
		for j := 0; j < length; j++ {
			d := s.bridge[index]
			cnt := (3 - extra) * d
			if a.direct {
				cnt = 2
			}
			s.bodies += cnt + extra
			s.bases = max(s.bases, cnt+extra*boolInt(j != 0))
			prods, prepared, outputs := c.work(index)
			s.preparations += 3 * d * nf * prepared
			s.products += nf * prods
			s.lifts += 2 * nf * outputs
			index++
		}
	}
	if pre > 0 {
		s.bases = max(s.bases, I, J, K, L)
	}
	if !c.shared {
		s.bases = s.bodies
	}
	md := 0
	for i := range a.blocks {
		m, _ := a.reverseAt(i)
		md += m
	}
	if a.outputOnly {
		md = 0
	}
	s.switches = nf * (pre*(I+r*J+r*K+L) + post*(U+H) + md*(G+V))
	s.lifts += nf * (pre*(I+r+r*K+1) + post*(U+2) + md*(1+V))
	s.matrix = nf * (pre*r*(b+2*(cols-1)) + md*2*(cols-1) + post*b)
	return s, nil
}

// Use the same large ciphertext ring as the one-product measurements.
// A fixed number of branches controls the heights of the public weights.
// Plans are public functions of the workload and target, never of its data.
func profileFor(c config, branches int) profile {
	const step = 2 << 16
	x := profile{n: 1 << c.logN, revBits: lastBits, Q: primes(60, 29, step), perLevel: !c.universal, direct: c.direct}
	x.outputOnly = c.outputOnly
	for _, d := range []int{3, 4, 5, 6, 8, 10, 15, 29} {
		sum := new(big.Int)
		for j := 0; j < d; j++ {
			v := productOf(x.Q[j*len(x.Q)/d : (j+1)*len(x.Q)/d])
			sum.Add(sum, v.Rsh(v, 1))
		}
		x.options = append(x.options, bridgeOption{d, sum})
	}
	if branches == 1 {
		t := primes(55, 4, step)
		x.P = append(append([]uint64{}, t...), primes(59, 11, step)...)
		x.factors = [][]uint64{t}
		x.fwd, x.rev = r, m
	} else {
		// Keep all factors distinct, each with its own NTT. Two branches
		// use two primes per branch. For >=4, one prime suffices.
		per := (220 + branches*55 - 1) / (branches * 55)
		width := (220 + branches*per - 1) / (branches * per)
		v := primes(width, branches*per, step)
		for i := 0; i < branches; i++ {
			x.factors = append(x.factors, v[i*per:(i+1)*per])
		}
		x.P = primes(59, 14, step)
		x.fwd, x.rev = 1, 1
	}
	x.groups = x.stages()
	return x
}

// Minimize a work estimate, not a claimed bound on CPU time. Weight
// transforms, public products and digit preparation separately. The
// recovered plan is always checked with the exact arithmetic bound.
func (s estimate) score() int {
	return 5*s.switches + 5*s.lifts + s.matrix + 12*s.products + s.preparations
}

func makePlan(c config) (plan, error) {
	var best plan
	if c.outputOnly && (c.again || c.engine == "dense") {
		return best, fmt.Errorf("output-only evaluation cannot request restored intermediate memory")
	}
	if c.again && !c.product {
		return best, fmt.Errorf("continuation requires a signed product")
	}
	if c.direct && c.universal {
		return best, fmt.Errorf("direct inputs are tied to a particular level")
	}
	if c.logN < 8 || c.logN > 16 || c.bits < 1 || c.bits > 64 || c.target < 1 || c.target > 200 {
		return best, fmt.Errorf("require logN 8..16, bits 1..64 and target 1..200")
	}
	if c.private && (c.product || c.threshold != 0) {
		return best, fmt.Errorf("a private comparison needs two encrypted inputs and no public threshold")
	}
	if !c.product && c.bits < 64 && c.threshold>>c.bits != 0 {
		return best, fmt.Errorf("threshold does not fit %d bits", c.bits)
	}
	if c.engine != "dense" && c.engine != "blocked" && c.engine != "auto" && c.engine != "single" {
		return best, fmt.Errorf("unknown engine %q", c.engine)
	}
	if !c.product && (c.window < 1 || c.window > 4) {
		return best, fmt.Errorf("window must be 1..4")
	}
	span := 1 + boolInt(c.private)
	steps := c.steps() / span
	// The client can encrypt every prefix before it learns the query.
	// Select a schedule at the worst public threshold. An edge digit
	// may later use fewer products, but must not change any key layout.
	worst := c
	if !c.product && !c.private {
		worst.threshold = 0
		for i := 1; i < steps; i++ {
			d := c.digit(i)
			if d.width > 1 {
				worst.threshold |= uint64(1) << d.shift
			}
		}
	}
	bestCost := math.MaxInt
	checkSchedule := func(a profile) bool {
		est, err := a.bound(worst)
		if err != nil {
			return false
		}
		score := est.score()
		if score < bestCost {
			name := "dense"
			if len(a.factors) > 1 {
				name = "blocked"
			}
			best = plan{a, est, name}
			bestCost = score
		}
		return true
	}
	consider := func(a profile) bool {
		if len(a.factors) == 1 && len(a.blocks) > 1 && c.product {
			a.firstRev = a.blocks[0]
		}
		// Fall back to the minimum switch schedule if weighting the
		// lifts would exceed this program's arithmetic budget.
		if !c.minSwitches && len(a.blocks) == 1 {
			w := a
			w.weighted = true
			w.groups = w.stages()
			if checkSchedule(w) {
				return true
			}
		}
		return checkSchedule(a)
	}
	for branches := 1; branches <= 8; branches++ {
		if (c.engine == "dense" || c.engine == "single") && branches > 1 || c.engine == "blocked" && branches == 1 {
			continue
		}
		a := profileFor(c, branches)
		for count := 1; count <= steps; count++ {
			if c.outputOnly && count != 1 {
				break
			}
			if c.engine == "dense" && count != steps {
				continue
			}
			skip := 0
			if count > 1 && branches > 1 {
				skip = 3
			}
			found := false
			for extra := 0; extra <= skip && steps-extra >= count; extra++ {
				rest := steps - extra
				a.blocks = make([]int, count)
				for i := range a.blocks {
					a.blocks[i] = span * (rest/count + boolInt(i < rest%count))
				}
				a.blocks[0] += span * extra
				// With no interpolation the reverse transform may need
				// only one or two output digits.
				if branches == 1 && count == 1 && c.engine != "dense" {
					for _, width := range []int{1, 2, 3} {
						trial := a
						trial.rev, trial.revBits = width, (219+width-1)/width
						trial.groups = trial.stages()
						if consider(trial) {
							found = true
							break
						}
					}
				}
				if consider(a) {
					found = true
				}
				if branches > 1 && count == 1 {
					// Try a more balanced split between p and q-p.
					trial := a
					trial.P = append(append([]uint64{}, a.P...), primes(58, 1, 2<<16)...)
					if consider(trial) {
						found = true
					}
				}
			}
			if found {
				break
			}
		}
	}
	if bestCost == math.MaxInt {
		return best, fmt.Errorf("no certified schedule at this target")
	}
	if worst.threshold != c.threshold {
		est, err := best.profile.bound(c)
		if err != nil {
			return plan{}, err
		}
		best.estimate = est
	}
	return best, nil
}
