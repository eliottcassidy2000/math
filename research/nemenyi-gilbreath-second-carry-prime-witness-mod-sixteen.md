# The second Pascal carry is visible on actual consecutive primes

At depth seven, two consecutive-prime windows have the same span, pointwise residues modulo 16, linear term, and both lower carry ledgers. Their half-gap apices are **0 and 8**. This isolates the second-carry layer of the [dyadic negative-fold formula](https://github.com/eliottcassidy2000/math/blob/fac5f577de00b40bf38bfe0b4c88c7e85f48832b/research/gauss-gilbreath-dyadic-mod-eight-first-carry-ledger.md) in actual primes rather than only in a free-fold model. It is an interior-window distinction, not a failure of the conjecture at the prime-2 wall.

## Exact witness

    204973, 204979, 204983, 205019, 205031, 205033, 205043, 205063, 205069
    844157, 844163, 844183, 844187, 844199, 844201, 844243, 844247, 844253

Both spans are 96 and their common residues modulo 16 are (13,3,7,11,7,9,3,7,13). Testing each odd integer in each closed interval by trial division up to its square root gives exactly these lists. Every even integer in the intervals is composite.

Use g as the top row of half-gaps, D=shift−1, and a_t as the row reached after t absolute-difference updates. For t=0,…,6 put m=6−t and f_(t,i)=max(0,−(Da_t)_i). Let L=(D^7 g)_0 and define S_v as the signed sum of f against the odd parts of the binomial coefficients in layer v, i.e. coefficients of valuation v retain their sign (−1)^(m−i) but are divided by 2^v. Thus the apex is L+Σ_v 2^(v+1) S_v. Exact replays give:

| start | L | S_0 | S_1 | S_2 | apex |
|---|---:|---:|---:|---:|---:|
| 204973 | −154 | 201 | −12 | −25 | 0 |
| 844157 | 630 | 41 | −92 | −42 | 8 |

So L mod 16 is 6 in both, S_0 mod 8 is 1, and S_1 mod 4 is 0. Only S_2 mod 2 differs. At d=7 the second-carry slots (t,i) are (0,3),(2,1),(2,3). Their unsigned negative parts are (5,0,0) and (5,3,14), respectively. **Just one of those three slots changes parity**, namely (2,1). The top half-gap rows for an independent replay are (3,2,18,6,1,5,10,3) and (3,10,2,6,1,21,2,3).

## Finite search certificate

A sieve through 2,000,000 produces 148,924 full nine-prime windows with odd first prime. A dictionary scan checks that 96 is the smallest shared span in that finite search having matching (residue word, L mod 16, S_0 mod 8, S_1 mod 4) and differing S_2 mod 2. This is neither an unbounded minimum nor an independence statement about the lower slots. The independent witness replay does not rely on minimality.

    P = all odd primes <= 2000000 by ordinary sieve
    best = infinity
    table = dictionary with key -> two optional starting primes
    for every contiguous block p of 9 elements in P:
        span = p[8]-p[0]
        if span > best: continue
        g = [(p[i+1]-p[i])/2 for i=0,...,7]
        L = sum((-1)^(7-i)*binom(7,i)*g[i] for i=0,...,7)
        S = [0,0,0]
        a = g
        for t=0,...,6:
            m = 6-t
            b = []
            for i=0,...,m:
                delta = a[i+1]-a[i]
                c = binom(m,i)
                v = valuation_2(c)
                S[v] += (-1)^(m-i)*(c/2^v)*max(0,-delta)
                append abs(delta) to b
            a = b
        key = (span, componentwise p mod 16, L mod 16, S[0] mod 8, S[1] mod 4)
        bit = S[2] mod 2
        if table[key][1-bit] exists: record witness and set best = span
        if table[key][bit] is absent: table[key][bit] = p[0]

The finite certificate highlights what the binary Rule 90 shadow misses: marks on the zero-carry and first-carry slots can agree after their precision is upgraded, while actual prime adjacency still permits the next carry layer to change the apex. See the [all-precision carry budget](https://github.com/eliottcassidy2000/abstract-structures/blob/8236aec99000798debe0465ca044e0a5fa676ff1/abstract-concepts/gilbreath-dyadic-all-precision-carry-budget.md) for the distinction between a sufficient ledger and a realizability theorem.
