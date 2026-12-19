//go:build !amd64 || purego

package main

const hasIFMA = false

func dotIFMA(*[8]uint64, *[129][8]uint64, poly, uint64, uint64) {
	panic("IFMA unavailable")
}

func weightedRow(*uint64, *uint64, []rowTerm, int, int, uint64, uint64) { panic("IFMA unavailable") }
func radixBatch(*uint64, *uint64, int, int, int, uint64)                { panic("IFMA unavailable") }
func dotFour(*[129][8]uint64, *uint64, *uint64, int, int)               { panic("IFMA unavailable") }
