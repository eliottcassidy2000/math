# Gilbreath moment parity threshold with an arbitrary pinned prefix

Extend the [two-pin parity threshold](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md). Pin the first $\ell\ge2$ entries and the common endpoint, fix gap moments $0,\ldots,m$, and require a common comparison sheet and top parities. Set $A=\ell+m$, $B=m+1$. The first width admitting mod-four apex ambiguity is $C-m+1$, where
* if $A\mathbin{\&}B=0$, then $C=A+B$;
* otherwise, start at the highest common set bit and go up to the first bit position $k$ zero in both bounds. Set $P=2^k$. Then $C=A+B+P-\max(A\bmod P,B\bmod P)$.

For instance, for three moments beyond span the width is 10 with two through five prefix pins, but 11 with six pins. This is sharp in the synthetic integer model, not a claim that its earliest allowed rows are prime.

## Proof

The integer moment kernel on half the top-row difference has basis $X^j(1-X)^m$, for $\ell\le j\le n-2-m$, by the same monic-division argument as in the two-pin case. On any common comparison sheet each apex coefficient has parity $\binom{n-1}{i}$, counting its paths irrespective of signs. Thus the basis direction at $j$ reads $\binom{n-1+m}{j+m}\bmod 2$ by Vandermonde. By binary Pascal parity the first width is the minimum of $a+b-m+1$ over $a\ge A$, $b\ge B$, $a\mathbin{\&}b=0$.

If the bounds conflict, the highest changed bit of a feasible pair must be above their highest common 1: neither bound could lose that common 1 without increasing a higher bit. At this highest change, one side changes 0 to 1, and the other bound must also be 0 there (its highest change cannot be 1 to 0). At bit $s$ the changed side therefore pays at least $2^s-(A\bmod 2^s)$ or the analogous charge for $B$. These costs are nondecreasing in $s$, since they round strictly up to multiples of nested dyadic powers. At the first eligible bit $k$, one can pay exactly either charge by setting that bit, clearing all lower bits on its side, and leaving the other side unchanged. There are no common bits above $k$, and the side that changed no longer has any bit below $k$.

For realizability start at any prescribed strictly increasing pinned prefix and choose the rest, with any prescribed parities, one entry at a time. Taking each new entry larger than the entire old right-edge sum by an arbitrarily large margin makes every new comparison positive with at least that margin, by successive subtraction. Take a margin larger than $2^n$ times the largest absolute coordinate of twice the selected basis vector. Perturb by that doubled vector: it does not touch the prefix or endpoint, preserves all comparisons (including ties inside the prefix), and changes the apex by 2 mod 4. The endpoint is chosen by the construction, not arbitrary.

A brute-force check over 5,050 ordered pairs $1\le B\le A\le 100$ agreed with the binary minimum formula.
