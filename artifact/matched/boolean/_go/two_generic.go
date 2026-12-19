//go:build !amd64 || purego

package main

func (q *basis) vectorDot(x state, c cipher) poly { return q.dot(x, c) }
