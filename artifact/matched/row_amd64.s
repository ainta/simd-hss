//go:build !purego

#include "textflag.h"

// Four independent accumulators, two chunks of eight for each state
// component. A row consists of 1..129 terms. Each term contains three
// pointers into a single limb. For a subfield weight the caller ensures
// that the broadcast period is a multiple of 16.
#define ZERO3(L,M,H) \
    VPXORQ L,L,L; \
    VPXORQ M,M,M; \
    VPXORQ H,H,H

#define MAC(L,M,H,X,W,WH) \
    VPSRLQ $52, X, Z24; \
    VPMADD52LUQ X, W, L; \
    VPMADD52HUQ X, W, M; \
    VPMADD52LUQ Z24, W, M; \
    VPMADD52HUQ Z24, W, H; \
    VPMADD52LUQ X, WH, M; \
    VPMADD52HUQ X, WH, H; \
    VPMADD52LUQ Z24, WH, H

#define REDUCE(L,M,H) \
    VPXORQ Z25,Z25,Z25; \
    VPMADD52LUQ L,Z29,Z25; \
    VPMADD52LUQ Z25,Z28,L; \
    VPMADD52HUQ Z25,Z28,M; \
    VPMULLQ Z25,Z30,Z26; \
    VPSRLQ $52,L,L; \
    VPADDQ L,M,M; \
    VPADDQ Z26,M,M; \
    VPXORQ Z25,Z25,Z25; \
    VPMADD52LUQ M,Z29,Z25; \
    VPMADD52LUQ Z25,Z28,M; \
    VPMADD52HUQ Z25,Z28,H; \
    VPMULLQ Z25,Z30,Z26; \
    VPSRLQ $52,M,M; \
    VPADDQ M,H,H; \
    VPADDQ Z26,H,H; \
    VPSUBQ Z28,H,Z25; \
    VPMINUQ Z25,H,H

TEXT ·weightedRow(SB), NOSPLIT, $0-72
    MOVQ x+0(FP), SI
    MOVQ tag+8(FP), DI
    MOVQ n+40(FP), CX
    MOVQ step+48(FP), R9
    VPBROADCASTQ m+56(FP), Z28
    VPBROADCASTQ negInv+64(FP), Z29
    VPSRLQ $52, Z28, Z30
    XORQ R8, R8
    XORQ R10, R10
    MOVQ R9, R11
chunk:
    ZERO3(Z0,Z1,Z2)
    ZERO3(Z3,Z4,Z5)
    ZERO3(Z6,Z7,Z8)
    ZERO3(Z9,Z10,Z11)
    MOVQ terms_base+16(FP), BX
    MOVQ terms_len+24(FP), R13
term:
    MOVQ (BX), AX
    MOVQ 8(BX), DX
    MOVQ 16(BX), R12
    VMOVDQU64 (AX)(R8*8), Z12
    VMOVDQU64 64(AX)(R8*8), Z13
    VMOVDQU64 (DX)(R8*8), Z14
    VMOVDQU64 64(DX)(R8*8), Z15
    CMPQ R9, $1
    JNE subfield
    VMOVDQU64 (R12)(R8*8), Z16
    VMOVDQU64 64(R12)(R8*8), Z17
    JMP loaded
subfield:
    VPBROADCASTQ (R12)(R10*8), Z16
    VMOVDQA64 Z16, Z17
loaded:
    VPSRLQ $52, Z16, Z18
    VPSRLQ $52, Z17, Z19
    MAC(Z0,Z1,Z2,Z12,Z16,Z18)
    MAC(Z3,Z4,Z5,Z13,Z17,Z19)
    MAC(Z6,Z7,Z8,Z14,Z16,Z18)
    MAC(Z9,Z10,Z11,Z15,Z17,Z19)
    ADDQ $24, BX
    DECQ R13
    JNZ term
    REDUCE(Z0,Z1,Z2)
    REDUCE(Z3,Z4,Z5)
    REDUCE(Z6,Z7,Z8)
    REDUCE(Z9,Z10,Z11)
    VMOVDQU64 Z2, (SI)(R8*8)
    VMOVDQU64 Z5, 64(SI)(R8*8)
    VMOVDQU64 Z8, (DI)(R8*8)
    VMOVDQU64 Z11, 64(DI)(R8*8)
    SUBQ $16, R11
    JNZ advance
    INCQ R10
    MOVQ R9, R11
advance:
    ADDQ $16, R8
    CMPQ R8, CX
    JNE chunk
    VZEROUPPER
    RET
