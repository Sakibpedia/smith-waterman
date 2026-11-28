package main

import "testing"

func TestLocalAlign(t *testing.T) {
	got := localAlign("AAACGTAAA", "TTACGTTT", 2, -1, -2)
	if got.Score <= 0 || got.A == "" || got.Start < 0 {
		t.Fatalf("unexpected %+v", got)
	}
}
