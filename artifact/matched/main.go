package main

import (
	"fmt"
	"os"
	"runtime"
)

func main() {
	runtime.GOMAXPROCS(1)
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "compare", "plan", "product", "private", "log":
			entry := programCLI
			if os.Args[1] == "log" {
				entry = logCLI
			}
			if err := entry(os.Args[1], os.Args[2:]); err != nil {
				fmt.Fprintln(os.Stderr, err)
				os.Exit(1)
			}
			return
		}
	}
	check(len(os.Args) == 2 || len(os.Args) == 3 && (os.Args[2] == "aes" || os.Args[2] == "tuned"), "expected scheme [aes|tuned]")
	aesShifts = len(os.Args) == 3
	tunedTensor = aesShifts && os.Args[2] == "tuned"
	if tunedTensor {
		switch os.Args[1] {
		case "ab", "ba", "paired", "tensor":
		default:
			panic("tuned is for Tensor C1/C2")
		}
	}
	name := "blake2xb"
	if aesShifts {
		name = "aes256ctr"
	}
	fmt.Printf("backend go=%s gomaxprocs=%d shifts=%s ifma=%t tuned=%t\n", runtime.Version(), runtime.GOMAXPROCS(0), name, hasIFMA, tunedTensor)
	switch os.Args[1] {
	case "full", "fused", "terminal":
		denseRun(16, schedule(os.Args[1]))
	case "small":
		denseRun(8, generic)
	case "test-fused":
		denseRun(8, fused)
	case "test-terminal":
		denseRun(8, terminal)
	case "residue180", "residue128":
		residueRun(15, os.Args[1])
	case "test-residue180", "test-residue128":
		residueRun(8, os.Args[1][5:])
	case "ab":
		traceRun(0)
	case "ba":
		traceRun(1)
	case "paired":
		traceRun(2)
	case "interval":
		intervalRun(false)
	case "interval175":
		intervalRun(true)
	case "tensor":
		tensorRun()
	default:
		panic("unknown scheme")
	}
}
