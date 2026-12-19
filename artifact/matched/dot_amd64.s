//go:build !purego

#include "textflag.h"

// B = 2^52. A 60-bit operand has the two digits x0 and x1,
// where x1 < 256. Accumulate L + M*B + H*B^2 without carries.
// L < 129*B, M < 387*B, H < 129*(2*256+2^16).
TEXT ·dotIFMA(SB), NOSPLIT, $0-56
    MOVQ dst+0(FP), DI
    MOVQ x+8(FP), SI
    MOVQ w_base+16(FP), BX
    MOVQ w_len+24(FP), CX
    VPBROADCASTQ m+40(FP), Z8
    VPBROADCASTQ negInv+48(FP), Z9
    VPSRLQ $52, Z8, Z10
    VPXORQ Z0, Z0, Z0
    VPXORQ Z1, Z1, Z1
    VPXORQ Z2, Z2, Z2
dot:
    VMOVDQU64 (SI), Z3
    VPBROADCASTQ (BX), Z4
    VPSRLQ $52, Z3, Z5
    VPSRLQ $52, Z4, Z6
    VPMADD52LUQ Z3, Z4, Z0
    VPMADD52HUQ Z3, Z4, Z1
    VPMADD52LUQ Z5, Z4, Z1
    VPMADD52HUQ Z5, Z4, Z2
    VPMADD52LUQ Z3, Z6, Z1
    VPMADD52HUQ Z3, Z6, Z2
    VPMADD52LUQ Z5, Z6, Z2
    ADDQ $64, SI
    ADDQ $8, BX
    DECQ CX
    JNZ dot

    // u = -L/m mod B. L+u*m is divisible by B. Fold its carry
    // into M. The product with the top 8 bits of m fits in one word.
    VPXORQ Z11, Z11, Z11
    VPMADD52LUQ Z0, Z9, Z11
    VPMADD52LUQ Z11, Z8, Z0
    VPMADD52HUQ Z11, Z8, Z1
    VPMULLQ Z11, Z10, Z12
    VPSRLQ $52, Z0, Z0
    VPADDQ Z0, Z1, Z1
    VPADDQ Z12, Z1, Z1

    // Repeat on M. The residual quotient is below m+2^24 < 2*m.
    VPXORQ Z11, Z11, Z11
    VPMADD52LUQ Z1, Z9, Z11
    VPMADD52LUQ Z11, Z8, Z1
    VPMADD52HUQ Z11, Z8, Z2
    VPMULLQ Z11, Z10, Z12
    VPSRLQ $52, Z1, Z1
    VPADDQ Z1, Z2, Z2
    VPADDQ Z12, Z2, Z2
    VPSUBQ Z8, Z2, Z0
    VPMINUQ Z0, Z2, Z2
    VMOVDQU64 Z2, (DI)
    VZEROUPPER
    RET

// Evaluate four independent destination moduli of a basis extension
// together. Each group shares the source lanes and the high eight bits.
// Four interleaved weight columns precede the moduli and negative inverses.
#define SET0(A,B,C) \
    VPXORQ A,A,A; \
    VPXORQ B,B,B; \
    VPXORQ C,C,C

#define DOTCOL(A,B,C,N) \
    VPBROADCASTQ N(BX),Z14; \
    VPSRLQ $52,Z14,Z15; \
    VPMADD52LUQ Z12,Z14,A; \
    VPMADD52HUQ Z12,Z14,B; \
    VPMADD52LUQ Z13,Z14,B; \
    VPMADD52HUQ Z13,Z14,C; \
    VPMADD52LUQ Z12,Z15,B; \
    VPMADD52HUQ Z12,Z15,C; \
    VPMADD52LUQ Z13,Z15,C

#define FOLD(A,B) \
    VPXORQ Z19,Z19,Z19; \
    VPMADD52LUQ A,Z17,Z19; \
    VPMADD52LUQ Z19,Z16,A; \
    VPMADD52HUQ Z19,Z16,B; \
    VPMULLQ Z19,Z18,Z20; \
    VPSRLQ $52,A,A; \
    VPADDQ A,B,B; \
    VPADDQ Z20,B,B

#define FINISHCOL(A,B,C,M,I) \
    VPBROADCASTQ M(BX),Z16; \
    VPBROADCASTQ I(BX),Z17; \
    VPSRLQ $52,Z16,Z18; \
    FOLD(A,B); \
    FOLD(B,C); \
    VPSUBQ Z16,C,A; \
    VPMINUQ A,C,C; \
    VMOVDQU64 C,(DI); \
    ADDQ DX,DI

TEXT ·dotFour(SB),NOSPLIT,$0-40
    MOVQ x+0(FP),SI
    MOVQ weights+8(FP),BX
    MOVQ out+16(FP),DI
    MOVQ count+24(FP),CX
    MOVQ stride+32(FP),DX
    SHLQ $3,DX
    SET0(Z0,Z1,Z2)
    SET0(Z3,Z4,Z5)
    SET0(Z6,Z7,Z8)
    SET0(Z9,Z10,Z11)
across:
    VMOVDQU64 (SI),Z12
    VPSRLQ $52,Z12,Z13
    DOTCOL(Z0,Z1,Z2,0)
    DOTCOL(Z3,Z4,Z5,8)
    DOTCOL(Z6,Z7,Z8,16)
    DOTCOL(Z9,Z10,Z11,24)
    ADDQ $64,SI
    ADDQ $32,BX
    DECQ CX
    JNZ across
    FINISHCOL(Z0,Z1,Z2,0,32)
    FINISHCOL(Z3,Z4,Z5,8,40)
    FINISHCOL(Z6,Z7,Z8,16,48)
    FINISHCOL(Z9,Z10,Z11,24,56)
    VZEROUPPER
    RET
