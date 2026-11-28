package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
)

var (
	_ = bufio.NewScanner
	_ = json.Marshal
	_ = math.Max
	_ = sort.Strings
	_ = strconv.Itoa
)

type Fasta struct {
	ID  string `json:"id"`
	Seq string `json:"sequence"`
}

func readFasta(path string) ([]Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Fasta
	var current *Fasta
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if strings.HasPrefix(line, ">") {
			out = append(out, Fasta{ID: strings.TrimSpace(line[1:])})
			current = &out[len(out)-1]
			continue
		}
		if current != nil && line != "" {
			current.Seq += strings.ToUpper(line)
		}
	}
	return out, scanner.Err()
}

func firstSeq(path string) (Fasta, error) {
	items, err := readFasta(path)
	if err != nil {
		return Fasta{}, err
	}
	if len(items) == 0 {
		return Fasta{}, fmt.Errorf("no sequences in %s", path)
	}
	return items[0], nil
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", "  ")
	fmt.Println(string(b))
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func usage(tool string) {
	fmt.Printf("usage: %s <input.fasta>\n", tool)
	os.Exit(2)
}

type LocalResult struct {
	Score float64 `json:"score"`
	A     string  `json:"aligned_a"`
	B     string  `json:"aligned_b"`
	Start int     `json:"start_a"`
}

func localAlign(a, b string, match, mismatch, gap float64) LocalResult {
	n, m := len(a), len(b)
	dp := make([][]float64, n+1)
	for i := range dp {
		dp[i] = make([]float64, m+1)
	}
	best, bi, bj := 0.0, 0, 0
	for i := 1; i <= n; i++ {
		for j := 1; j <= m; j++ {
			sub := mismatch
			if a[i-1] == b[j-1] {
				sub = match
			}
			v := math.Max(0, math.Max(dp[i-1][j-1]+sub, math.Max(dp[i-1][j]+gap, dp[i][j-1]+gap)))
			dp[i][j] = v
			if v > best {
				best, bi, bj = v, i, j
			}
		}
	}
	i, j := bi, bj
	var x, y []byte
	for i > 0 && j > 0 && dp[i][j] > 0 {
		sub := mismatch
		if a[i-1] == b[j-1] {
			sub = match
		}
		if dp[i][j] == dp[i-1][j-1]+sub {
			x = append(x, a[i-1]); y = append(y, b[j-1]); i--; j--
		} else if dp[i][j] == dp[i-1][j]+gap {
			x = append(x, a[i-1]); y = append(y, '-'); i--
		} else {
			x = append(x, '-'); y = append(y, b[j-1]); j--
		}
	}
	rev(x); rev(y)
	return LocalResult{best, string(x), string(y), i}
}

func rev(b []byte) {
	for i, j := 0, len(b)-1; i < j; i, j = i+1, j-1 {
		b[i], b[j] = b[j], b[i]
	}
}

func main() {
	if len(os.Args) < 3 {
		fmt.Println("usage: smith-waterman <a.fasta> <b.fasta>")
		os.Exit(2)
	}
	a, err := firstSeq(os.Args[1]); die(err)
	b, err := firstSeq(os.Args[2]); die(err)
	emit(localAlign(a.Seq, b.Seq, 2, -1, -2))
}
