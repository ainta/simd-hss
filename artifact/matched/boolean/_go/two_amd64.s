//go:build !purego
#include "textflag.h"

// Compute (x b + y a)/2^64 mod m. For z=x b+y a let
// u=-z/m mod 2^64. Add u m to z in three uncarried IFMA
// columns with radix B=2^52. The three columns L,M,H satisfy
// L<3B, M<9B, H<2^21 for m<2^60. Thus no vector addition
// wraps. (z+u m)/2^64 = H*2^40 + floor((M+floor(L/B))/2^12)
// is below 2m. Only the multiplication defining u uses wraparound.

#define PAIRSETUP \
    MOVQ dst+0(FP), DI; \
    MOVQ x+8(FP), SI; \
    MOVQ y+16(FP), DX; \
    MOVQ b+24(FP), R8; \
    MOVQ a+32(FP), R9; \
    MOVQ n+40(FP), CX; \
    VPBROADCASTQ m+48(FP), Z30; \
    VPBROADCASTQ negInv+56(FP), Z31; \
    VPSRLQ $52, Z30, Z29

#define PAIRLOAD \
    VMOVDQU64 (SI), Z0; \
    VMOVDQU64 (R8), Z1; \
    VMOVDQU64 (DX), Z2; \
    VMOVDQU64 (R9), Z3; \
    VPMULLQ Z0, Z1, Z4; \
    VPMULLQ Z2, Z3, Z5; \
    VPXORQ Z10, Z10, Z10; \
    VPXORQ Z11, Z11, Z11; \
    VPMADD52LUQ Z0, Z1, Z10; \
    VPMADD52HUQ Z0, Z1, Z11; \
    VPMADD52LUQ Z2, Z3, Z10; \
    VPMADD52HUQ Z2, Z3, Z11; \
    VPADDQ Z4, Z5, Z4; \
    VPMULLQ Z4, Z31, Z4

#define CROSS(X,Y,U,V) \
    VPMADD52LUQ U, Y, Z11; \
    VPMADD52HUQ U, Y, Z12; \
    VPMADD52LUQ X, V, Z11; \
    VPMADD52HUQ X, V, Z12; \
    VPMADD52LUQ U, V, Z12

#define CORRECT \
    VPSRLQ $52, Z4, Z5; \
    VPMADD52LUQ Z4, Z30, Z10; \
    VPMADD52HUQ Z4, Z30, Z11; \
    VPSRLQ $52, Z10, Z10

#define PAIRNEXT \
    VPSUBQ Z30, Z11, Z13; \
    VPMINUQ Z11, Z13, Z11; \
    VMOVDQU64 Z11, (DI); \
    ADDQ $64, DI; \
    ADDQ $64, SI; \
    ADDQ $64, DX; \
    ADDQ $64, R8; \
    ADDQ $64, R9; \
    SUBQ $8, CX; \
    JNZ again; \
    VZEROUPPER; \
    RET

TEXT ·twoWide(SB), NOSPLIT, $0-64
    PAIRSETUP
again:
    PAIRLOAD
    VPXORQ Z12, Z12, Z12
    VPSRLQ $52, Z0, Z6
    VPSRLQ $52, Z1, Z7
    VPSRLQ $52, Z2, Z8
    VPSRLQ $52, Z3, Z9
    CROSS(Z0,Z1,Z6,Z7)
    CROSS(Z2,Z3,Z8,Z9)
    CORRECT
    CROSS(Z4,Z30,Z5,Z29)
    VPADDQ Z10, Z11, Z11
    VPSLLQ $40, Z12, Z12
    VPSRLQ $12, Z11, Z11
    VPADDQ Z12, Z11, Z11
    PAIRNEXT

// When m<B the only high input digit is u_1. Its product
// u_1*m is below 2^64 but adding it could carry. Use both
// IFMA columns, retaining the same unrestricted proof.
TEXT ·twoSmall(SB), NOSPLIT, $0-64
    PAIRSETUP
again:
    PAIRLOAD
    VPXORQ Z12, Z12, Z12
    CORRECT
    VPMADD52LUQ Z5, Z30, Z11
    VPMADD52HUQ Z5, Z30, Z12
    VPADDQ Z10, Z11, Z11
    VPSLLQ $40, Z12, Z12
    VPSRLQ $12, Z11, Z11
    VPADDQ Z12, Z11, Z11
    PAIRNEXT
