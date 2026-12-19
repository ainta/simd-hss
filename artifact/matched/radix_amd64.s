//go:build !purego

#include "textflag.h"

// The vector loop evaluates up to eight adjacent mixed-radix butterflies.
// Leave x in its original Montgomery domain by using ordinary weights.
// x*u/B = x_hi*u + x_lo*u/B for B=2^52. Low products and the
// subtraction may wrap mod 2^64. The residual of the entire row fits.
#define READ(X,Y) \
    VMOVDQU64 (SI), K1, X; \
    VPSRLQ $52,X,Y; \
    ADDQ R8,SI

#define ADD(X,Y) \
    VPBROADCASTQ (BX),Z20; \
    VPBROADCASTQ 8(BX),Z21; \
    VPMULLQ X,Z20,Z22; \
    VPMADD52HUQ X,Z21,Z18; \
    VPMULLQ Y,Z21,Z23; \
    VPADDQ Z22,Z17,Z17; \
    VPADDQ Z23,Z18,Z18; \
    ADDQ $16,BX

TEXT ·radixBatch(SB), NOSPLIT, $0-48
    MOVQ x+0(FP),DI
    MOVQ weights+8(FP),R12
    MOVQ n+16(FP),R9
    MOVQ dist+24(FP),R8
    SHLQ $3,R8
    MOVQ width+32(FP),R10
    VPBROADCASTQ m+40(FP),Z16
    MOVQ $255,AX
    KMOVW AX,K1
next:
    CMPQ R9,$8
    JGE full
    MOVQ $1,AX
    MOVQ R9,CX
    SHLQ CX,AX
    DECQ AX
    KMOVW AX,K1
full:
    MOVQ DI,SI
    READ(Z0,Z1)
    READ(Z2,Z3)
    CMPQ R10,$2
    JE ready
    READ(Z4,Z5)
    CMPQ R10,$3
    JE ready
    READ(Z6,Z7)
    CMPQ R10,$4
    JE ready
    READ(Z8,Z9)
    CMPQ R10,$5
    JE ready
    READ(Z10,Z11)
    CMPQ R10,$6
    JE ready
    READ(Z12,Z13)
ready:
    MOVQ R12,BX
    MOVQ R10,R11
    MOVQ DI,SI
row:
    VPXORQ Z17,Z17,Z17
    VPXORQ Z18,Z18,Z18
    ADD(Z0,Z1)
    ADD(Z2,Z3)
    CMPQ R10,$2
    JE done
    ADD(Z4,Z5)
    CMPQ R10,$3
    JE done
    ADD(Z6,Z7)
    CMPQ R10,$4
    JE done
    ADD(Z8,Z9)
    CMPQ R10,$5
    JE done
    ADD(Z10,Z11)
    CMPQ R10,$6
    JE done
    ADD(Z12,Z13)
done:
    VPMULLQ Z18,Z16,Z19
    VPSUBQ Z19,Z17,Z17
    VPSRLQ $54,Z17,Z19
    VPMULLQ Z19,Z16,Z19
    VPSUBQ Z19,Z17,Z17
    VPSUBQ Z16,Z17,Z19
    VPMINUQ Z19,Z17,Z17
    VMOVDQU64 Z17,K1,(SI)
    ADDQ R8,SI
    DECQ R11
    JNZ row
    ADDQ $64,DI
    SUBQ $8,R9
    JG next
    VZEROUPPER
    RET
