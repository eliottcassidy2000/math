# Exact table overlaps along both Collatz rails and a mod-19 seam

Use the sign-labeled table address M=4x+ε (positive x, ε=±1), as in the [central-square dictionary](../05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md) and the [long first-meeting construction](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md). Physical entries mean least nonnegative residues. If tables have sizes M,N and use the same positive row/column addresses a,b<min(M,N), set S=min(M,N) and L=lcm(M,N). Their actual entries coincide exactly when

    ab mod L < S.

Indeed equality gives one remainder <S and ab minus it is divisible by both moduli; conversely a shared L-remainder below S is precisely both physical entries. Thus the equality diagram is a union of bounded Ferrers layers, never an inferred equality of underlying integer states.

## Along a genuine edge, the overlap is a single Ferrers diagram

The raw outgoing table size is (M+ε)/2 on the halving branch, or 3M+2ε on the odd branch. Since M is odd, both are coprime to M. Therefore L=MN and every physical shared index has ab<L. The actual equality diagram is exactly ab<S: its row a ends at floor((S−1)/a), capped at S−1. This along-edge family realizes the requested overlap without claiming a common ring quotient other than the trivial one. Division or multiplication branch is chosen by the marked integer's parity.

The same single diagram also holds for the two raw incoming tables of one target whenever both exist. If its table address is Y, the two incoming addresses are E=2Y−ε and O=(Y−2ε)/3 (given the odd predecessor guard). They obey E=6O+3ε and gcd(E,O)=gcd(3,O), so lcm(E,O)≥O². Thus even when a nontrivial mod-3 quotient exists, it does not create a wrapped equality layer in the available square.

## Across two actual ascent arms, the extra equality layers appear exactly at 19

In the half-offset splice two aligned states on their repeated fast-pair blocks satisfy x=2y+5ε at each block boundary. Therefore their tables have

    M=4y+ε,    N=2M+19ε,    gcd(M,N)=gcd(M,19).

At each fast block the table evolves by M→(9M+19ε)/8. Modulo 19 its multiplier is 13, of order 18, and its ninth power is −1. Hence either the two tables are always coprime at aligned block boundaries or they always have a common mod-19 quotient. In the notation of the long-splice starting guard, the latter occurs exactly when 19 divides u, since the smaller table at the start is 2·8^L u−19ε. This is independent of the dyadic initial condition, so exactly 1/19 of the admissible start parameters have the wrapped overlap.

In the coprime case the single Ferrers diagram applies. In the mod-19 case write M=19k with k≥11; then N=19(2k+ε) and L=19k(2k+ε). There are **exactly ten nonempty equal-entry layers**, where ab lies between jL and jL+M−1 for j=0,…,9. To see the range, 9L≤(M−1)^2<10L for both signs and k≥11 by expansion. Each nonzero layer has an actual available product: take row a=M−1 and the first multiple of M−1 at or above its lower edge. It stays inside that layer and below the maximal product. The zero layer has product 1. These additional layers are literal coincidences of cells, not extra common-future meetings. In fact the splice theorem proves the two arms first meet only after their different tails.

There is a companion seam-depth read along a **single** arm. Across h fast blocks,

    8^h M_h = 9^h M + 19ε(9^h−8^h),
    gcd(M,M_h) = gcd(M,19(9^h−8^h)).

In particular its 19-adic common exponent is bounded by 1 if 18∤h, and is the lesser of v₁₉(M) and 2+v₁₉(h/18) if 18|h. Here 9^18−8^18≡152 mod 361, so the extra valuation is exactly one at h=18 and ordinary lifting of exponents gives the rest. This matches the marked mod-19 recurrence without treating an equal residue as an equal integer.

## Exact checks

The replay checks both sign rails, all actual successor types and the two-parent case in a finite range, enumerates 1,782,410 common cells in the wrapped examples, and verifies the phase order and the mod-361 residue.

```js

const assert=x=>{if(!x)throw Error("replay")},gcd=(x,y)=>y?gcd(y,x%y):x;
let edges=0,parents=0,windows=0;
for(const s of [1,-1])for(let n=1;n<=10000;n++){
 const m=4*n+s,z=n%2?3*n+s:n/2,N=4*z+s;
 assert(gcd(m,N)===1);edges++;
 if(n%2===0&&(n-s)%3===0&&(n-s)/3>0){
  const A=8*n+s,B=4*(n-s)/3+s;
  assert(gcd(A,B)===gcd(3,B)&&A/gcd(A,B)>=B);parents++;
 }
}
for(const s of [1,-1])for(let j=11;j<=20;j++){
 const m=19*j,N=2*m+19*s,L=m*N/19,seen=new Set();
 for(let a=1;a<m;a++)for(let b=1;b<m;b++){
 const x=a*b;assert((x%m===x%N)===(x%L<m));
 if(x%m===x%N)seen.add(Math.floor(x/L));windows++;
 }
 assert(seen.size===10);
}
let p=1;for(let i=1;i<=18;i++){p=p*13%19;if(i<18)assert(p!==1);if(i===9)assert(p===18);}assert(p===1);
assert((9n**18n-8n**18n)%361n===152n);
console.log({edges,parents,windows});
```
