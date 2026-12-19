//go:build !purego

package main

import (
	capabilities "golang.org/x/sys/cpu"
	"os"
)

var hasIFMA = os.Getenv("HSS_DISABLE_IFMA") != "1" && capabilities.X86.HasAVX512F && capabilities.X86.HasAVX512DQ && capabilities.X86.HasAVX512IFMA

// dotIFMA computes eight dot products modulo m. The public weights are
// in Montgomery form for R=2^104. Inputs and outputs are ordinary residues.
// Precondition: 1..129 rows, all operands below 2^60, 2^30 < m < 2^60.
//
//go:noescape
func dotIFMA(dst *[8]uint64, x *[129][8]uint64, w poly, m, negInv uint64)

//go:noescape
func weightedRow(x, tag *uint64, terms []rowTerm, n, step int, m, negInv uint64)

//go:noescape
func radixBatch(x, weights *uint64, n, dist, width int, m uint64)

//go:noescape
func dotFour(x *[129][8]uint64, weights, out *uint64, count, stride int)
