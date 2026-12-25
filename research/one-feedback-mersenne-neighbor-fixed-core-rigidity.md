# Classify bounded-offset Mersenne rails with a fixed central contact core

Extend the [one-feedback Mersenne construction](https://github.com/eliottcassidy2000/each-problem/commit/6f507e78ff730a38b5de447966762c46d2ad021e) and the [Ferrers tariff](https://github.com/eliottcassidy2000/each-problem/commit/08a7a09ea81a6f1b268355c76c954c4b682105fe). The nearby target 2^k−3 has a positive exact infinite family for **even** k≥6; 2^k+1 has a trivial one-feedback rail. Moreover the entire named fixed-core shape has a rigidity rule explaining why the obvious central-core method cannot give 2^k−3 for odd k.

For a binary contact word b of length m, define h(b)=1+Σ_(i<j) b_i(1−b_j) w_(j−i), w_1=2 and w_d=2^(d−1) for d≥2. If b starts with 1 and ends with 0, h is the Hamilton path count of the actual strong one-feedback tournament with m+1 sites. Formula holds also as an inversion polynomial of internal words with other endpoint marks.

Fix a nonempty core C of length l beginning and ending in 1. Let
    b(a,s,C)=1 0^a C 0^(a+s),
with fixed integer s and a sufficiently large that both zero lengths are positive. Write A(C)=Σ_(i=0)^(l−1) c_i 2^i and B(C)=Σ_i c_i 2^(l−1−i). Both odd.

**Exact expansion.** With m=1+2a+s+l,
    h(b)=2^(m−1)+2^a(2^s B−A)+h(C)+1−B.

Proof: the first 1 contributes 2^(m−1)−2^a A, since every possible subsequent position has weight w and the core ones delete precisely those summands. Contributions from core ones into the final a+s zeros are (2^(a+s)−1)B+1, the +1 coming from the adjacent last core one. The internal inversion contribution is h(C)−1; add the overall constant 1. This proves the displayed identity.

Consequently h(b)−2^(m−1) stays bounded as a grows iff s=0 and C is a palindrome: 2^s B=A implies s=0 because A and B are odd, and A=B means reversal symmetry of the binary digits. In this case the offset is exactly h(C)+1−B, independent of a. This is an exact binary digit/mark constraint, not a numerical search.

## First three near-Mersenne rails

If l≥3, a useful lower fence is
    B−h(C)≥2^(l−2).
Indeed for any one at i≤l−3 its maximal later contribution with final position forced one is 2^(l−2−i); the one at l−2 contributes zero, as does the last one. Compare these to the binary weights in B, including its final unit. The first one already supplies a deficit at least 2^(l−2). Equality is attained by C=10^(l−2)1.

Hence for offsets +1, −1, −3 we need only the finite palindrome cores of lengths at most four. Direct values:
* C=1 gives offset +1, m even.
* C=11 or 101 gives offset −1, respectively m odd or even.
* C=1001 gives offset −3, m odd (no other palindrome core gives that offset).

The new construction is
    b=1 0^a 1001 0^a,  a≥1,
    h(b)=2^(2a+4)−3.
So for every even k≥6 the odd count 2^k−3 has a strong one-feedback realization at k+2 vertices, one below the Mersenne center in the +2 count coordinate. At the same order the Mersenne count 2^k−1 is the C=11 core with a+1 zeros on either side. The upper neighbor 2^k+1 exists at every m=k+1≥3 from the single leading 1 followed by k zeros (without any central core). The central-core family with C=1 gives an alternate realization for odd k.

For odd k the lower neighbor is *not* excluded in arbitrary contact words: e.g. m=12, word 100101100100 yields 2045=2^11−3. It is only excluded from fixed-C two-growing-zero-block rails with a fixed offset s. This is why the even/odd issue is structural rather than a conjecture about all near-Mersenne numbers.

Exact direct word check, including the known odd-k counterexample to an unrestricted claim:
```js
function h(b){let s=0n,H=1n,p=0n;
 for(let v of b){let x=BigInt(v);if(!x)H+=s+p;s=2n*s+x;p=x}
 return H;
}
for(let a=1;a<=100;a++){
 let z="0".repeat(a),b="1"+z+"1001"+z,k=BigInt(2*a+4);
 if(h(b)!==(1n<<k)-3n)throw Error("rail");
}
if(h("100101100100")!==2045n)throw Error("odd-k example");
```
The recurrence accumulates the binary weighted sum of earlier ones; the extra previous bit accounts for w_1=2. Independent finite search through m=18 found both lower-neighbor hits and gaps at different orders, so do not infer odd-k global nonexistence.

Archive connections: [S91 Mersenne audit](https://github.com/eliottcassidy2000/math/commit/a3edd35acafad541fe5e3bfab1f8e82563e03080), [two-scale witness](https://github.com/eliottcassidy2000/math/commit/209c795feebbf77b91b0a47e09d0df7429f60421), [staircase Walsh vanishing](https://github.com/eliottcassidy2000/math/commit/34053d3a6ae56dc3159139c9bfd49c05a5c3cc5d), [two-ended endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe). The two large end contributions cancel only under literal binary reversal; the remaining finite core prices the exact center. No global Chan–Pak or minimum-order claim for arbitrary tournaments.
