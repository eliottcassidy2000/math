# Sharp online row 192 under any two erased dense divisor tests

With all prime-divisibility tests available except **any fixed pair of erased tests**, every possible arrived-band prefix of the 8,388,608-half-gap fixture is binary at row 192 wherever that row exists. This holds with no future bands, exact gap magnitudes, or supplied terminal endpoint. It is sharp even at the final prefix: [Hardy's adjacent balanced witness](https://github.com/eliottcassidy2000/math/blob/fd51bb51beb8fa1fa1ab84a3720ec5b1c27f84ea/research/hardy-gilbreath-row192-five-dense-erasure-pairs-sharp-online.md) admitting 20,831,253=3×6,943,751 has a nonbinary row-191 cell, and all following positions can be actual. The earlier upper bound in that note covered only five pairs; this scan covers every pair simultaneously.

## State invariant

Start at prime 3. Preserve each triple (current position, set of missing prime tests used so far, exact right diagonal through row 192). For each coarse half-gap choice append the candidate position. A prime adds no label and a composite adds all its distinct prime factors. A label bigger than two is impossible with two erased primes and is discarded. For two equal positions **and equal diagonals**, a smaller label dominates a superset. A smaller label cannot dominate a different diagonal merely because their positions agree. This is the essential difference from the [endpoint-only scan](https://github.com/eliottcassidy2000/math/blob/8ab2a5442323f4c706cc23663fc4a35168cc4507/research/euclid-gilbreath-dense-two-erasure-unmarked-endpoint.md), which needs only five records.

As usual, on appending half-gap g, new diagonal value zero is g and new value r is the absolute difference of old value r−1 and new value r−1. Retaining only the last diagonal through row 192 is exact for later updates. The max at row 192 was 1, and the frontier never exceeded 32 records. All final records have position 148,948,157. This bounds the finite right-edge row, not Gilbreath on the infinite prime sequence, and does not give a sparse 20-test certificate.

[Executable C++ verifier](https://github.com/eliottcassidy2000/math/blob/4222dd380cfb169e56a51c0ef29ec652c7548c11/research/euclid-gilbreath-dense-two-erasure-row192.cpp). Compile with C++20 and optimization, then run with arguments 8388608 192. Output:

```
rank 1048576 max 27 live 4
rank 2097152 max 27 live 5
rank 3145728 max 27 live 3
rank 4194304 max 31 live 3
rank 5242880 max 31 live 2
rank 6291456 max 31 live 5
rank 7340032 max 31 live 2
rank 8388608 max 32 live 3
PASS N=8388608 D=192 max=32 endpoint_true=148948157 rowmax=1
end 148948157 label 47,3169109
end 148948157 label 0,0
end 148948157 label 173,860971
```
