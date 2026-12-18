# Antipodal Delsarte bounds for fixed Rule 30 reads at larger fault budgets

**Proved.** At the marked pivot −41 of the folded Rule 30 tape of length 131,072:
- A fixed bank correcting **three wrong replies** needs at least **30** reads. The same lower bound holds for two wrong replies plus two flagged erasures.
- A fixed bank correcting **four wrong replies** needs at least **34** reads. The same applies to any error/erasure budget requiring distance at least nine.

These are lower bounds, not constructions of lengths 30 or 34. They improve the respective simple Hamming-information counts of 29 and 33. They do not change the [53-read two-lie upper bound](rule30-two-lie-53-fixed-offsets.md) nor the [two-lie trade obstruction](rule30-53-bank-two-delete-one-insert-obstruction.md).

## Two finite dual certificates

A fixed bank of n offsets gives a binary code C of size 131072 if it identifies phases, and simultaneous half-period translation complements its words. For error budget t and marked erasure budget e it needs distance at least 2t+e+1. Define A_i=|C|⁻¹ times the number of ordered codeword pairs at distance i. Then A_0=A_n=1, A_i=A_(n−i), ∑A_i=|C|. For each binary Krawtchouk polynomial
```
K_j(i) = ∑_(h=0)^j (−1)^h binom(i,h) binom(n−i,j−h),
```
the moment ∑ A_i K_j(i) is nonnegative: it is |C|⁻¹ times the sum, over all j-coordinate character masks, of the squared character sum over C. All certificates below involve even j, so P(i)=P(n−i). The nontrivial support for distance d is therefore d≤i≤n−d.

| n | d | j values | Integer weights in P | P(0) | P(i) on d≤i≤n−d |
|---:|---:|:---|:---|---:|---:|
| 29 | 7 | 2,4,6,8,22,24,26,28 | 84,28,7,1,1,7,28,84 | 10813230 | −210 |
| 33 | 9 | 2,4,6,8,26,28,30,32 | 165,45,9,1,1,9,45,165 | 32439825 | −495 |

Direct substitution in the displayed binomial expression gives these integer identities. Nonnegativity gives |C|≤2+2P(0)/|P(d)|. At 29 this is 102985+1/7, too small. At 33 it equals 131072, but equality would force *each* positively weighted moment to vanish. In particular the j=2 moment vanishes. Each pair of chosen offsets must then have zero correlation, since the corresponding square is one of the nonnegative terms. [Shannon's exact zero-lag census](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) proves that the zero-correlation Cayley graph modulo the half-period has clique number three. Repeated offset classes cannot escape: equal or opposite columns have nonzero correlation. Thus the length-33 equality code cannot come from a Rule 30 offset bank. Smaller lengths would extend to these lengths by appending reads and maintaining the distance, so they too are excluded.

## Replay

~~~js
function C(n,k){
 if(k<0||k>n)return 0n;let r=1n;
 for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);
 return r;
}
function K(n,k,i){
 let r=0n;
 for(let h=0;h<=k;h++)r+=(h&1?-1n:1n)*C(i,h)*C(n-i,k-h);
 return r;
}
for(const [n,d,J,W,P0,c] of [
 [29,7,[2,4,6,8,22,24,26,28],[84,28,7,1,1,7,28,84],10813230n,210n],
 [33,9,[2,4,6,8,26,28,30,32],[165,45,9,1,1,9,45,165],32439825n,495n]
]){
 const P=i=>J.reduce((s,j,k)=>s+BigInt(W[k])*K(n,j,i),0n);
 if(P(0)!==P0)throw Error("zero");
 for(let i=d;i<=n-d;i++)if(P(i)!==-c)throw Error("middle "+i);
}
~~~

## Archive connections

[Planar rook-conflict relays](https://github.com/eliottcassidy2000/math/commit/2f5ed59539889c2698b51f7ea3aa69838c4d5c4b) turn side-information coincidence into a conflict edge. Here equality turns offset coexistence into a zero-correlation clique condition. [The Mac Lane comparison pentagon](https://github.com/eliottcassidy2000/math/commit/59c1381527ac1a07041fa374b896c88f038ee2f0) separates a coherent comparison from simply forgetting its marked overlaps; the clique step similarly uses a named pair read, not just the total code size. [Fano Frobenius erasures](https://github.com/eliottcassidy2000/math/commit/8df56f561905fe0a29747d7bcc5352d4e4eb0c07) show rank and orbit length alone do not control the named reads; here the even moment equality supplies precisely the missing constraint on which actual reads can coexist.
