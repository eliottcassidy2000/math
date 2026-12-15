# A first failure through prime endpoint \(10^{16}\) cannot use 6 → 4 → 3 → 2

**FINITE-EXACT, with the cited span and primality bounds.** Let
\(q_0=3,q_1=5,\ldots\) enumerate odd primes, \(g_i=(q_{i+1}-q_i)/2\)
and \(D x_i=|x_{i+1}-x_i|\). A Gilbreath first failure at \(N\)
means \((D^N g)_0=h\ge2\) with every earlier left entry at most 1.
This definition uses the usual leading gap from 2 to 3, since the
leading 1 updates to \(|1-2(D^N g)_0|\).

For **every** such first failure with \(q_{N+1}\le 10^{16}\), the
path obtained by tracing the larger parent to the top cannot have the
successive distinct heights \(6,4,3,2\) in forward order, irrespective
of the durations and turns. In fact the same computation excludes
**all** profiles with exactly three strict decreases for which the
starting height and the height after the first decrease are both even.

This is a branch exclusion. It does not verify Gilbreath for every
profile through that bound. In particular \(6,5,4,3,2\) has four
decreases. The [earlier two-depth reduction](gilbreath_height_six_to_two_nested_plateau_timing_20261214.md)
helps explain why extending the result to that route requires a
different test. No asymptotic threshold beyond which the branch is
impossible is proved.

## 1. The two incompatible intervals

Let the three drops be \(G\to K\to J\to h\), into rows \(1,u,s+1\).
The first drop is immediate since all half-gaps are positive. The last
drop is necessarily 1, so \(J=h+1\) and \(s\) is the last earlier wall
1. In detail, take that last earlier 1, which exists since \(g_0=1\).
The row there is \(1,\ldots,1,h+1\). The first departure from a
constant 1 reaches the left edge after exactly its offset. Hence the
intervening zeros force all but the last site to equal 1, and only
\(h+1\) can be at distance \(h\ge2\) from 1. After that the rightmost
height stays \(h\) against zeros until it reaches the wall.

A path of constant positive height \(H\) expands a support consisting
entirely of multiples of \(H\) in its entrance row. Start from the one
site of value \(H\). At each extension the new extreme passes up to
sign modulo \(H\) through the skipped sibling's cone, since all old
sites are multiples. The sibling is zero, so the extreme is a multiple
too. This works when the direction changes.

* Applied at \(K\), the \(u\) top half-gaps supporting its last cell
  have all their first differences divisible by \(K\). They include
  \(G\), so when \(G,K\) are even all these gaps are even. The \(u+1\)
  consecutive primes are in one class modulo 4. For the requested
  branch the stronger conclusion is \(g_i\equiv2\bmod4\).
* Applied at \(J\), the **last** \(s+1\) gaps have every entry in
  row \(u\) divisible by \(J\), hence also in every later row up to
  \(s\). For the requested branch \(J=3\).

Consider a band of prime endpoints with \(s\ge S\), and a dyadic
\(R<S\). It suffices to prove the following properties up to the
band's upper endpoint \(X\).

1. Every consecutive packet of \(R\) gaps contains primes from both
   odd classes modulo 4. This gives \(u<R\).
2. Every consecutive packet of \(S\) gaps contains a full row-\(R\)
   cone of height **exactly 1**. This contradicts the divisibility
   by \(J\ge3\) on the terminal interval.

Thus a sparse collection of short witnesses suffices even when neither
the source nor the drop times are known. The numbers \(R,S\) measure
counts of gaps. The next two sections explain the conversion between
rank and prime value in each direction.

## 2. Certify \(s\ge S\) by one pair of gap bits

For \(S=2^e\), the sheared Rule 90 operator gives
\[
                 (D^Sg)_j\bmod2=(g_j+g_{S+j})\bmod2 .
\]
If this is odd then at least one left parity in rows \(S,\ldots,S+j\)
is odd. Indeed the Pascal transform of the first \(j+1\) entries of
row \(S\) is lower triangular with diagonal 1. Thus after the prime
\(B_e=q_{S+j+1}\), any first failure has \(s\ge S\). The lower endpoint
is **strict**, so all these wall entries precede the failure.

The checker finds the first mismatch \(j<64\) at each exponent below.
It obtains \(q_S\) as prime number \(S+2\), checks its prime count,
and uses consecutive primes thereafter. It checks the full initial
triangle through \(B_{17}=1742579\) until the entire remaining row
is binary. Each successive band is \((B_e,X]\) with \(X\) the next
\(B_e\), or \(10^{16}\) in the last band.

## 3. Certify both packet properties by regular grids in prime value

Set \(t=\lfloor e/2\rfloor+3\), \(R=2^t\), and
\[
        A=R\lfloor0.69t\rfloor,\qquad B=S\lfloor0.34e\rfloor .
\]
If all primes in an \(R\)-gap packet beginning at \(p\) were in one
class mod 4, its span would exceed \(A\). Otherwise it would have
\(R\) further primes of that class in \((p,p+A]\).
[Montgomery–Vaughan, Theorem 2, (1.10) and (1.12)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)
bound this count strictly below \(A/\log(A/4)<R\), since
\(\lfloor0.69t\rfloor\ge7\) and \(0.69<\log 2\).
Likewise **every** \(S\)-gap packet has span greater than \(B\), since
\(2B/\log B<S\). The starting prime is excluded from these counts.

Use grid points \(x=3+jL\le X,\ j\ge0\). For the first property take
\(L=A-\lfloor A/32\rfloor\). For the second take
\(L=B-\lfloor B/8\rfloor\). At each point the witness must fit inside
\([x,x+A-L]\) or \([x,x+B-L]\) respectively. The first point at or
after the packet's starting prime fits with the **entire** witness
inside the packet, by the span inequalities. Thus there is no need for
a random sampling assumption. A sample near \(X\) may read past \(X\).
Only samples wholly contained in a hypothetical packet are used to
contradict it.

For the first grid the checker finds two primes of opposite mod-4
signs. Intervening primes have no effect. It uses strong probable-prime
tests to the first twelve prime bases, deterministic here by
[Sorenson–Webster, Theorem 1.1](https://arxiv.org/pdf/1509.00864#page=2).
All tested values are below \(2^{54}\). The Montgomery products and
their reduction numerators fit unsigned 128-bit arithmetic. The
inverse of the odd modulus modulo \(2^{64}\) uses six Newton steps
starting at precision one bit. A control compares the test with a
sieve on \(1,\ldots,2000000\).

For the second grid take the first \(R+65\) primes at or above \(x\).
Use all \(R+64\) intervening gaps. Verify that their **integer** row
becomes binary by depth \(R\). The checker inspects the maximum every
16 rows, so the depths reported are upper bounds. Also check at least
one pair of half-gaps separated by \(R\) with different parity.
Binary rows stay binary. Thus Rule 90 certifies an actual 1 on row
\(R\), which is the needed contradiction. Parity by itself would allow
3. The program checks all spans and that each input fits 16 bits before
storing it. Absolute differences never increase the maximum. ∎

## 4. Results and replay

There were 26,765,883 mod-4 tests of intervals and 312 integer
triangles on the second grid. The maximum observed distance from a
first-grid point to completion of its pair was 1,026. The largest
second-grid span from the starting point was 2,467,014,044.
The table records the mismatch offset and the actual counts per band.

| \(e\) | \(j\) | \(X\) | \(R\) | First grid | Second grid | Binary by |
|---:|---:|---:|---:|---:|---:|---:|
| 17 | 0 | 34136099 | 2048 | 2458 | 60 | 128 |
| 21 | 1 | 645155309 | 8192 | 10162 | 51 | 192 |
| 25 | 3 | 11891268463 | 32768 | 37460 | 51 | 240 |
| 29 | 0 | 215187847783 | 131072 | 154065 | 51 | 304 |
| 33 | 2 | 1870358526871 | 524288 | 283270 | 23 | 336 |
| 36 | 4 | 16149760533493 | 2097152 | 567802 | 23 | 368 |
| 39 | 1 | 67756520645549 | 4194304 | 1111702 | 11 | 368 |
| 41 | 2 | 283634652716567 | 8388608 | 2326840 | 12 | 448 |
| 43 | 3 | 579863159340599 | 16777216 | 2229842 | 6 | 416 |
| 44 | 0 | 1184895616862051 | 33554432 | 2144222 | 6 | 528 |
| 45 | 2 | 2420094683001907 | 33554432 | 4379473 | 6 | 560 |
| 46 | 1 | 4940729268330797 | 67108864 | 4470443 | 6 | 560 |
| 47 | 1 | 10000000000000000 | 67108864 | 9048144 | 6 | 624 |

The [checker](../04-computation/experiments/gilbreath_six_sparse_grids.cpp)
used [primecount with its bundled primesieve](https://github.com/kimwalisch/primecount/tree/944be2c814430951f39d52f7f6588ce24e093f99).
One run took about 141 seconds elapsed on an Apple M2. The following
commands use an out-of-tree build. They require CMake, Git and a C++17
compiler with unsigned 128-bit integers.

    dir=$(mktemp -d)
    git clone https://github.com/kimwalisch/primecount.git "$dir/pc"
    git -C "$dir/pc" checkout 944be2c814430951f39d52f7f6588ce24e093f99
    cmake -S "$dir/pc" -B "$dir/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON
    cmake --build "$dir/build" -j3
    clang++ -O3 -std=c++17 -pthread -I"$dir/pc/include" -I"$dir/pc/lib/primesieve/include" \
        04-computation/experiments/gilbreath_six_sparse_grids.cpp \
        "$dir/build/libprimecount.a" "$dir/build/lib/primesieve/libprimesieve.a" -o "$dir/six"
    "$dir/six" > "$dir/results"
    cat "$dir/results"

For a second rank calculation run the following after the checker.
All 13 of these Deléglise–Rivat counts agreed with \(2^e+2\). The two
algorithms share a library. The prime-rank values are computational
inputs to this finite result.

    python3 - "$dir" <<'PY'
    import pathlib, subprocess, sys
    root = pathlib.Path(sys.argv[1])
    for line in (root/'results').read_text().splitlines():
        if line.startswith('anchor'):
            e, p = map(int, line.split()[1:3])
            a = int(subprocess.check_output([root/'build/primecount', str(p), '--deleglise-rivat', '--threads=2']))
            if a != 2**e + 2:
                raise ArithmeticError(line)
            print(e, p, a)
    PY

## What remains

An all-depth proof needs two estimates on compatible scales. For example,
write \(L_4(X)\) for the maximum number of consecutive gaps whose vertices
are all in one class modulo 4 up to \(X\). It would suffice in each later
band to know \(L_4(X)<R<S\) and to find an integer row-\(R\) height 1
in every \(S\)-gap packet, with the same anchored lower bound on \(s\).
The [analytic bounds](gilbreath-three-decreases.md) still leave a wide
interval of possible entrances. They do not guarantee this joint choice.

The [Collatz parity decoder](gilbreath-six-collatz.md) gives a different
test for the direct branch when a packet is known only up to the choices
\(6k\pm1\). The [level-change result](gilbreath-six-arithmetic.md)
constrains its earlier plateau. There are two distinct obstacles to
combining these tests into a proof. [Nonprime first failures](gilbreath-six-pascal-entrance.md)
can obey the timing and the exact residue constraints, while
[local words passing every prime wheel](gilbreath-six-ramp.md) can
have both plateaus long without the required timing. Neither provides
a counterexample on consecutive primes.
