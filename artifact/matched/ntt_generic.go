//go:build !amd64 || purego

package main

type fastNTT struct{}

func prepareNTT(*negacyclic) *fastNTT     { return nil }
func (*fastNTT) forward([]uint64, uint64) { panic("IFMA unavailable") }
func (*fastNTT) inverse([]uint64, uint64) { panic("IFMA unavailable") }
func weightScale(poly, uint64)            { panic("IFMA unavailable") }
