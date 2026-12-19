"""Wire this experiment into a temporary copy of the archived sources.

Every replacement has a unique anchor. The build verifies the hashes of
the source tree before making the copy. Do not run this file in place.
"""
from pathlib import Path
import sys


def replace(path, old, new):
    f = Path(path)
    t = f.read_text()
    if t.count(old) != 1:
        raise RuntimeError(f"unexpected {path} source around {old!r}")
    f.write_text(t.replace(old, new))


if Path.cwd() in {Path(__file__).resolve().parent, Path(__file__).resolve().parents[1]}:
    sys.exit("use build.sh to work on a copy")

replace("main.go", "func main() {", "func main() {\n if boolCLI() {return}")
replace("diagonal.go", "uint(firstBits*d)", "uint(s.radixBits*d)")
replace("interval.go", "\tq, p, d := newBasis", """
    return intervalModuli(n,t,P,D)
}

func intervalModuli(n,t int,P,D []uint64) *intervalProgram {
    q, p, d := newBasis""")

# Reuse the two typed memory checks and the measured, assigned-load
# evaluator for each C1 grid. Leave assigned_test.go in the tests.
t = Path("assigned_test.go").read_text()
t = t[t.index("func (a *traceProgram) assignedServer"):t.index("func TestAssignedLoad")]
f = "assigned_bool.go"
Path(f).write_text('package main\nimport "fmt"\n'+t.replace("assignedServer", "assignedServerBits"))
replace(f, "assignedRun(mode int)", "assignedRunBits(mode int)")
replace(f, "const slots = 162", "")
replace(f, "a := makeTrace()", "a := traceLayout()\n slots:=len(a.addresses[0])")
replace(f, "a.assignedSetup(", "a.setupBits(")
replace(f, "a.path(", "a.pathBits(")
replace(f, "out.mult.aut == []int{8, 9, 17}[mode] && out.mult.DD == []int{10, 11, 21}[mode]",
        "out.mult.aut == a.publicPairs-1 && out.mult.DD == out.mult.aut + out.load.DD")
for f in ["assigned_bool.go", "tensor.go"]:
    replace(f, "t.small(slots, 3), t.small(slots, 3)",
            "tensorInput(slots,t), tensorInput(slots,t)")

replace("tensor.go", "pr := primes(54, 10, 2*m)", """width,count := 54,10
    if booleanLimbs!=0 {width,count=booleanWidth,booleanLimbs}
    pr := primes(width,count,2*m)""")
replace("tensor.go", "pr[:5]", "pr[:count/2]")
replace("tensor.go", "pr[5:]", "pr[count/2:]")
replace("tensor.go", "tensorBase(kimAxes())", "tensorBase(tensorLayout())")
replace("tensor.go", "check(z.count == []int{54, 19, 42}[j],",
        "check(booleanLayout!=0 || z.count == []int{54, 19, 42}[j],")
replace("tensor.go", "check(v.publicPairs == 33,",
        "aut,_:=tensorCheck(v)\n check(v.publicPairs == aut+1,")
replace("tensor.go", "check(out.mult.aut == 32 && out.mult.DD == 34 && out.mult.matrix == 116 && out.mult.outer == 34,",
        "aut,weights:=tensorCheck(e.tensorProgram)\n check(out.mult.aut==aut && out.mult.DD==aut+2 && out.mult.matrix==weights+1 && out.mult.outer==aut+2,")
replace("validation.go", "target := 180", 'target := 180\n if booleanLimbs!=0 || scheme=="bks" {target=60}')


# Specialize the same butterfly traversal to one IFMA digit. For m<2^49,
# x<8m<2^52, so floor(x floor(2^52 w/m)/2^52) is at most one below
# floor(xw/m). The low 52 bits of xw minus the estimate times m give
# the actual residue in [0,2m). Keep the original range conventions.
def narrow_names(s):
    for op in ("forwardStage", "inverseStage", "forwardTail", "inverseHead"):
        s = s.replace(op, op + "49")
    return s


src = Path("ntt_amd64.s").read_text()
small = src[:src.index("// Vector twiddle")] + r"""
#define MULCONST(X,Y) \
    VPXORQ Z8, Z8, Z8; \
    VPXORQ Y, Y, Y; \
    VPMADD52HUQ X, Z5, Z8; \
    VPMADD52LUQ X, Z4, Y; \
    VPMADD52LUQ Z8, Z27, Y; \
    VPANDQ Z26, Y, Y

""" + src[src.index("// Forward takes"):src.index("TEXT ·canonical")]
small = small.replace("    VPSLLQ $2, Z28, Z30", r"""    VPSLLQ $2, Z28, Z30; \
    VPXORQ Z27, Z27, Z27; \
    VPSUBQ Z28, Z27, Z27; \
    MOVQ $4503599627370495, R8; \
    VPBROADCASTQ R8, Z26""")
Path("narrow_amd64.s").write_text(narrow_names(small))

f = "ntt_amd64.go"
src = Path(f).read_text()
decls = src[src.index("//go:noescape\nfunc forwardStage"):src.index("//go:noescape\nfunc canonical")]
replace(f, "//go:noescape\nfunc canonical", narrow_names(decls)+"//go:noescape\nfunc canonical")
for direction in ("forward", "inverse"):
    start = "func (s *fastNTT) "+direction+"(x []uint64, m uint64) {"
    body = src.split(start)[1].split("\n}")[0]
    replace(f, start, start+"\n if m < 1<<49 {"+narrow_names(body)+"\n return\n }")
replace("kernels_test.go", "28, 31, 42, 44, 51, 52, 53, 55, 58, 59, 60",
        "28, 31, 37, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 55, 58, 59, 60")


# Share the accelerated two-product kernel across all schemes.
dot = "func (q *basis) dot2(x state, c cipher) poly {"
replace("compact.go", dot, dot+"\n if hasIFMA && q.n%8==0 {return q.vectorDot(x,c)}")


# An identity requires no switch when the source and destination keys
# coincide. Keep its contribution in the correct basis until the sum.
replace("dense.go", """g := k.images[j]
	tag := e.dec""", """g := k.images[j]
    if binaryKernels && g.ct.a==nil {
        v:=state{e.p.copy(x.x),e.p.copy(x.tag)}
        e.save(e.p,k.id,v)
        return v
    }
	tag := e.dec""")
replace("compact.go", "value, tag poly\n}", "value, tag poly\n local *poly\n}")
replace("compact.go", "return giants{e.p.zero(), e.p.zero()}", "return giants{e.p.zero(), e.p.zero(), nil}")
replace("compact.go", "return giants{e.p.zero(), e.q.zero()}", "return giants{e.p.zero(), e.q.zero(), new(poly)}")
replace("compact.go", "rot := k.images[i]\n\te.p.addPermuted", """rot := k.images[i]
    if binaryKernels && rot.ct.a==nil {
        check(*g.local==nil,"duplicate identity")
        e.p.add(g.value,z.x)
        e.p.put(z.x)
        *g.local=z.tag
        return
    }
	e.p.addPermuted""")
replace("compact.go", "y.tag = e.consume(e.qp, g.tag)", """y.tag = e.consume(e.qp, g.tag)
    if *g.local!=nil {
        e.p.add(y.tag,*g.local)
        e.p.put(*g.local)
    }""")
replace("compact.go", "rot := k.images[j]\n\t\ttag := q.dot2", """rot := k.images[j]
        if binaryKernels && rot.ct.a==nil {
            q.plus(sum,z)
            q.drop(z)
            continue
        }
		tag := q.dot2""")

# The handoff to the last giant steps is now audited directly in R_q.
replace("stream.go", "val.keys = append(val.keys, tk)",
        "if binaryKernels {tk=append(tk,k.a.q.embed(x))}\n val.keys=append(val.keys,tk)")
replace("dense.go", """z := e.rotate(ch[d], a, k.baby, i)
			u := e.takeState(e.pq, z)
			e.inner += 2""", """var u state
            if binaryKernels {
                u=e.liftedBaby(a,k.baby,i)
            } else {
                z:=e.rotate(ch[d],a,k.baby,i)
                u=e.takeState(e.pq,z)
                e.inner+=2
            }""")


# All Boolean procedures use a common output field. Preserve the
# archived, signed protocol's default when running its regression tests.
replace("validation.go", "%257 == uint64(x[i]*y[i]+257)%257",
        "%shareMod() == uint64(x[i]*y[i]+int64(shareMod()))%shareMod()")
replace("validation.go", "modU(h, 257)", "modU(h, shareMod())")
replace("validation.go", 'modulus=257 peak_kib=%d ok=1\\n", val.seen, vc.seen*val.savedBasis[0].n, slots, u.Maxrss',
        'modulus=%d peak_kib=%d ok=1\\n", val.seen, vc.seen*val.savedBasis[0].n, slots, shareMod(), u.Maxrss')
replace("program.go", 'modulus=257 ok=1\\n", n, report.accepted, report.tagChecks, report.boundaries',
        'modulus=%d ok=1\\n", n, report.accepted, report.tagChecks, report.boundaries, shareMod()')


# Small powerful-basis primes also admit the row reduction used for
# 54-bit Tensor limbs. For B=2^52 and m<B the high input word is zero.
# Each residual is in [0,2m), so the sum of a radix-7 row is <14m.
# For 2^k(1-2^-9)<m<2^k, one final correction at shift k suffices.
small = Path("radix_amd64.s").read_text().replace("·radixBatch(", "·smallRadix(")
small = small.replace("    VPSRLQ $52,X,Y; \\\n", "")
small = small.replace("    VPMULLQ Y,Z21,Z23; \\\n", "")
small = small.replace("    VPADDQ Z23,Z18,Z18; \\\n", "")
small = small.replace("    MOVQ $255,AX", """    MOVQ m+40(FP),R11
    BSRQ R11,R11
    INCQ R11
    VPBROADCASTQ R11,Z15
    MOVQ $255,AX""")
small = small.replace("VPSRLQ $54,Z17,Z19", "VPSRLVQ Z15,Z17,Z19")
Path("radixsmall_amd64.s").write_text(small)
replace("dot_amd64.go", "//go:noescape\nfunc radixBatch", """//go:noescape
func smallRadix(x, weights *uint64, n, dist, width int, m uint64)

//go:noescape
func radixBatch""")
replace("dot_generic.go", "func radixBatch(", """func smallRadix(*uint64,*uint64,int,int,int,uint64){panic("IFMA unavailable")}
func radixBatch(""")
replace("radix.go", "func radixWeights", """func vectorPrime(m uint64) bool {
    width:=bits.Len64(m)
    return (width==54 || width<=52) && m > (1<<width)-(1<<(width-9))
}
func radixWeights""")
replace("radix.go", "radixBatch(&x[start+k*s.step], &wide[k*2*w*w], s.step, d, w, f.m)",
        """if f.m<1<<52 {
            smallRadix(&x[start+k*s.step], &wide[k*2*w*w], s.step,d,w,f.m)
        } else {radixBatch(&x[start+k*s.step], &wide[k*2*w*w], s.step,d,w,f.m)}""")
src = Path("fft.go").read_text()
pattern = "f.m < 1<<54 && f.m > (1<<54)-(1<<45)"
assert src.count(pattern)==2
Path("fft.go").write_text(src.replace(pattern,"vectorPrime(f.m)"))
replace("kernels_test.go", "primes(54, 10, 2*512*243)[9]",
        "primes(54, 10, 2*512*243)[9],primes(48,4,2*256*125)[3],primes(51,4,2*81*5*49)[3],primes(52,4,2*81*25*49)[3]")

