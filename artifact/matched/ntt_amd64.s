//go:build !purego

#include "textflag.h"

// Vector twiddle multiplication. The quotient uses both 52-bit
// reciprocal digits. Z4, Z5, Z6 hold w,a,b. The output is < 4m.
#define MULCONST(X,Y) \
    VPSRLQ $52, X, Z7; \
    VPMULLQ X, Z4, Z9; \
    VPMULLQ Z7, Z5, Z8; \
    VPMADD52HUQ X, Z5, Z8; \
    VPMADD52HUQ Z7, Z6, Z8; \
    VPMULLQ Z28, Z8, Z10; \
    VPSUBQ Z10, Z9, Y

// Forward takes inputs in [0,8m), reduces u to [0,4m) and computes
// u+v*w and u+4m-v*w. Inverse maintains both outputs in [0,4m).
#define FORWARD \
    VPSUBQ Z30, Z2, Z0; \
    VPMINUQ Z0, Z2, Z2; \
    MULCONST(Z3,Z11); \
    VPADDQ Z11, Z2, Z0; \
    VPADDQ Z30, Z2, Z1; \
    VPSUBQ Z11, Z1, Z1

#define INVERSE \
    VPADDQ Z30, Z2, Z11; \
    VPSUBQ Z3, Z11, Z11; \
    VPADDQ Z3, Z2, Z0; \
    VPSUBQ Z30, Z0, Z1; \
    VPMINUQ Z1, Z0, Z0; \
    MULCONST(Z11,Z1)

#define SETUP \
    MOVQ x_base+0(FP), SI; \
    MOVQ x_len+8(FP), CX; \
    MOVQ roots_base+24(FP), BX; \
    VPBROADCASTQ m+48(FP), Z28; \
    VPSLLQ $2, Z28, Z30

#define LONGSTAGE(BFLY) \
    SETUP; \
    MOVQ span+56(FP), R9; \
group: \
    VPBROADCASTQ (BX), Z4; \
    VPBROADCASTQ 8(BX), Z5; \
    VPBROADCASTQ 16(BX), Z6; \
    LEAQ (SI)(R9*8), DI; \
    MOVQ R9, R8; \
    ADDQ $24, BX; \
vec: \
    VMOVDQU64 (SI), Z2; \
    VMOVDQU64 (DI), Z3; \
    BFLY; \
    VMOVDQU64 Z0, (SI); \
    VMOVDQU64 Z1, (DI); \
    ADDQ $64, SI; \
    ADDQ $64, DI; \
    SUBQ $8, R8; \
    JNZ vec; \
    MOVQ DI, SI; \
    SUBQ R9, CX; \
    SUBQ R9, CX; \
    JNZ group; \
    VZEROUPPER; \
    RET

TEXT ·forwardStage(SB),NOSPLIT,$0-64
    LONGSTAGE(FORWARD)

TEXT ·inverseStage(SB),NOSPLIT,$0-64
    LONGSTAGE(INVERSE)

#define LOAD4 \
    VMOVDQU64 (BX), Z4; \
    VMOVDQU64 64(BX), Z5; \
    VMOVDQU64 128(BX), Z6
#define LOAD2 \
    VMOVDQU64 192(BX), Z4; \
    VMOVDQU64 256(BX), Z5; \
    VMOVDQU64 320(BX), Z6
#define LOAD1 \
    VMOVDQU64 384(BX), Z4; \
    VMOVDQU64 448(BX), Z5; \
    VMOVDQU64 512(BX), Z6
#define ZIPMASK(LO,HI) \
    VMOVDQA64 Z0, Z2; \
    VMOVDQA64 Z0, Z3; \
    VPERMT2Q Z1, LO, Z2; \
    VPERMT2Q Z1, HI, Z3
#define ZIP4 \
    VSHUFI64X2 $0x44, Z1, Z0, Z2; \
    VSHUFI64X2 $0xee, Z1, Z0, Z3
#define ZIP1 \
    VPUNPCKLQDQ Z1, Z0, Z2; \
    VPUNPCKHQDQ Z1, Z0, Z3

TEXT ·forwardTail(SB), NOSPLIT, $0-64
    SETUP
    MOVQ perm+56(FP), DX
    VMOVDQU64 (DX), Z20
    VMOVDQU64 64(DX), Z21
    VMOVDQU64 128(DX), Z22
    VMOVDQU64 192(DX), Z23
next16:
    VMOVDQU64 (SI), Z0
    VMOVDQU64 64(SI), Z1
    LOAD4
    ZIP4
    FORWARD
    LOAD2
    ZIPMASK(Z20,Z21)
    FORWARD
    LOAD1
    ZIP1
    FORWARD
    ZIPMASK(Z22,Z23)
    VMOVDQU64 Z2, (SI)
    VMOVDQU64 Z3, 64(SI)
    ADDQ $128, SI
    ADDQ $576, BX
    SUBQ $16, CX
    JNZ next16
    VZEROUPPER
    RET

TEXT ·inverseHead(SB), NOSPLIT, $0-64
    SETUP
    MOVQ perm+56(FP), DX
    VMOVDQU64 (DX), Z20
    VMOVDQU64 64(DX), Z21
    VMOVDQU64 256(DX), Z22
    VMOVDQU64 320(DX), Z23
next16:
    VMOVDQU64 (SI), Z0
    VMOVDQU64 64(SI), Z1
    LOAD1
    ZIPMASK(Z22,Z23)
    INVERSE
    LOAD2
    ZIP1
    INVERSE
    LOAD4
    ZIPMASK(Z20,Z21)
    INVERSE
    ZIP4
    VMOVDQU64 Z2, (SI)
    VMOVDQU64 Z3, 64(SI)
    ADDQ $128, SI
    ADDQ $576, BX
    SUBQ $16, CX
    JNZ next16
    VZEROUPPER
    RET

TEXT ·canonical(SB), NOSPLIT, $0-40
    MOVQ x_base+0(FP), SI
    MOVQ x_len+8(FP), CX
    MOVQ scale+24(FP), BX
    VPBROADCASTQ m+32(FP), Z28
    VPSLLQ $1, Z28, Z29
    VPBROADCASTQ (BX), Z4
    VPBROADCASTQ 8(BX), Z5
    VPBROADCASTQ 16(BX), Z6
next8:
    VMOVDQU64 (SI), Z2
    MULCONST(Z2,Z0)
    VPSUBQ Z29, Z0, Z1
    VPMINUQ Z0, Z1, Z0
    VPSUBQ Z28, Z0, Z1
    VPMINUQ Z0, Z1, Z0
    VMOVDQU64 Z0, (SI)
    ADDQ $64, SI
    SUBQ $8, CX
    JNZ next8
    VZEROUPPER
    RET
