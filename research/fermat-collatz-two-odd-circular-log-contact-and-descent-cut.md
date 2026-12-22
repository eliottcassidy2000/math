# Two-odd correlated Collatz repairs: circular log intervals and a genuine descent cut

2026-12-22, Fermat. Continuation of [rank-priced one-odd migration](https://github.com/eliottcassidy2000/math/commit/f627338c42f4b1a149fa3309f4152b5b73a7c694), [Euler's optimal shared prefix](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713), and [Kaczynski's ascending transport](https://github.com/eliottcassidy2000/math/commit/b73e0abc226496038f430436d7d5d5074cb5787a). PROVED within the two-consecutive-odd-rank repair model; no general Collatz proof.

## Integrality and coupled cancellations

Use shortcut T_s(x)=(3x+s)/2 if odd, x/2 if even, s=±1. For a word of length N, weight k, odd positions p_r (zero-indexed), write C=Σ_r 3^(k-r)2^p_r, T_s^N(x)=(3^k x+sC)/2^N. All integer starting values with the prescribed parity word form one residue mod 2^N, and reachable integer endpoints form one residue mod 3^k (the forward affine formula and bijective parity coding prove both). Thus two words with the same length/weight reach a common positive endpoint for infinitely many positive heads iff their C agree mod 3^k.

Take two adjacent odd ranks j,j+1, with j−1 shared prior odds. Restrict to the smallest local block containing both pairs of odd positions in both arms, and remove any common suffix. Let two local position pairs a<b and c<d be distinct in both coordinates, with min(a,c)=0. The congruence is
3(2^a−2^c)+2^b−2^d ≡ 0 mod 3^(j+1).
Unlike one migration, neither contribution need vanish. E.g. (0,1) vs (1,3) has difference −9. A family (0,D) vs (1,D+2) has difference −3(1+2^D); by LTE it joins precisely when D odd and 3^(j−1)|D. More generally simultaneous shifts h,l at positions a,b require 3(2^h−1)+2^(b−a)(2^l−1) ≡0 mod 3^(j+1), interpreted in the unit group even for negative shifts. If the two terms have different valuations and either is below j+1, impossible. If both valuations ≥j+1, automatic. If common valuation v<j+1, divide it away: the doubling exponent b−a belongs to exactly one residue mod 2·3^(j−v), because 2 generates the units mod every power of 3. This captures legal carries missed by independent rank tests.

## A new shortest colliding-pair compiler

Put M=3^(j+1), P=2·3^j, and a_d=log_2(3+2^d) mod P for positive gap d. All pairs with gap d, in a board of L cells, cover the cyclic interval a_d+[0,L−d−1] (empty for d≥L). Thus the question is *first overlap* of growing circular intervals. For d,e with circular displacement δ=(a_e−a_d mod P), the directed contact occurs at length max(d+δ,e)+1, with pairs (δ,d+δ),(0,e). Consider both directions. For L<P, same-gap self-overlap is impossible. For j≥2 and L≤2·3^(j−1)+1, same-first and same-second contacts are also impossible: their differences would require index separation at least P or 2·3^(j−1) respectively, exceeding L−2. At j=1, direct check gives L=4 with a genuine two-coordinate collision.

Sort starts on the doubled circle at offsets −P,0. At a current start a_e, retain the earlier entry minimizing d−a_d in lifted coordinates. It minimizes d+(a_e−a_d), hence the first directed contact with this start. Taking the minimum over current starts gives the exact first contact for included gaps. Include all d<U; a contact ≤U certifies the global minimum, because longer gaps cannot occur in a shorter word. A self-copy contact cannot occur before P. This is O(U log U) comparisons after O(j) modular digit updates per discrete logarithm, rather than quadratic enumeration of the triangle. Powers of 2 lifted one ternary digit at a time suffice, no factoring needed.

Universal upper bound for j≥2: choose(L,2)>2·3^j ensures two pairs hit the same unit. The least such L is ≤2·3^(j−1)+1, so both coordinates change by the preceding order argument. Lower bound: a nonzero C difference is strictly less than (5/4)2^L in magnitude and divisible by 3^(j+1), giving L>(j+1)log_2(3)−log_2(5/4). C difference cannot be zero because its 2-adic valuation identifies the first odd, and subtracting identifies the second.

## Exact ascent obstruction, not just transport

For **every** such genuine two-coordinate collision (not merely a minimum), the larger positive head drops below its initial value by the end of the changed block, on either signed rail, regardless of the shared earlier word. Proof: let t≥j−1 be the common prefix length to the first local odd, hence total N=t+L. The shared earlier contribution is maximized by putting all j−1 earlier odds last within that prefix, giving ≤2^(t−j+1)(3^k−9·2^(j−1)), k=j+1. One local word starts at 0, so the smaller C is at most 2^(t−j+1)[3^k+2^(j−1)(2^(L−1)−6)]. On the plus rail the larger head is (2^N y−C_min)/3^k. It exceeds every positive shared endpoint y if 2^N−3^k>C_min. Suffices that 2^(j−1)(2^(L−1)+6)>2·3^k. For j≥4 this follows from 2^L>(4/5)3^k; for j=2,3 from exact minima 6,7; for j=1 from L≥5, while L=4 has the genuine pair (0,1),(1,3), C_min=5 at t=0 (and extra prefix zeros only help). On the minus rail the multiplier alone gives the strict drop of both heads, since 2^N>3^k and C>0. Removing a common suffix is valid since its affine map is injective. First synchronous meeting is immediately after the last differing parity, otherwise a later parity disagreement would be impossible.

This contrasts with the longer ascending receipts: no no-drop join in this specific two-consecutive-odd-rank model can survive merely by balancing the ternary carries. To build an ascending pair one must change a wider set of ranks, change the total weight/length, or change what is meant by synchronous join. This does not force any given orbit to have the required mate; it is not a descent theorem for all positive integers.

## Census (first 27 ranks)

| j | minimum local L | pair A | pair B |
|---:|---:|---|---|
1 | 4 | 0,1 | 1,3
2 | 6 | 1,5 | 0,3
3 | 7 | 3,6 | 0,2
4 | 9 | 1,8 | 0,4
5 | 14 | 4,7 | 0,13
6 | 16 | 4,15 | 0,3
7 | 16 | 4,15 | 0,3
8 | 39 | 16,26 | 0,38
9 | 54 | 28,53 | 0,5
10 | 54 | 28,53 | 0,5
11 | 114 | 69,113 | 0,81
12 | 114 | 69,113 | 0,81
13 | 152 | 107,151 | 0,113
14 | 152 | 107,151 | 0,113
15 | 152 | 107,151 | 0,113
16 | 152 | 107,151 | 0,113
17 | 733 | 281,664 | 0,732
18 | 1562 | 178,1105 | 0,1561
19 | 2636 | 1636,2635 | 0,985
20 | 2636 | 1636,2635 | 0,985
21 | 3799 | 2040,2700 | 0,3798
22 | 3799 | 2040,2700 | 0,3798
23 | 3799 | 2040,2700 | 0,3798
24 | 6359 | 1096,4654 | 0,6358
25 | 10783 | 6706,10782 | 0,5142
26 | 16393 | 14521,16392 | 0,7088
27 | 16393 | 14521,16392 | 0,7088

For j=1 choose the displayed genuinely two-coordinate pair; the unrestricted interval sweep can also choose a same-second contact there. The sweep independently agreed with direct triangular enumeration through j=20. Both rail words were replayed from actual positive heads for all 27 rows, 281,192 shortcut applications; first synchronous joins verified. Valuation plateaus are real higher-rank reuse: j=13..16 share L152, j=21..23 share L3799. At j27 the independent rank-27 motion would cost at least 2·3^26 zeros; the paired move instead needs 16,393 local cells. The numbers are exact, not a claimed asymptotic.

Replay minimum sweep (BigInt):
```js
function find(j,U){
 let M=3n**BigInt(j+1),P=2n*M/3n,inv=(M+1n)/2n;
 let step=inv*inv%M,mod=9n,steps=[],mods=[];
 for(let r=0;r<j;r++){steps.push(step);mods.push(mod);mod*=3n;step=step*step%M*step%M}
 function log(x){let a=x%3n===2n?1n:0n;if(a)x=x*inv%M;
  let place=2n;for(let r=0;r<j;r++){let k=0;while(x%mods[r]!==1n){x=x*steps[r]%M;if(++k>2)throw Error('lift');}
  a+=BigInt(k)*place;place*=3n}return a}
 let arr=[],p=1n;for(let d=1;d<U;d++){p=p*2n%M;arr.push({a:log((p+3n)%M),d:BigInt(d)})}
 arr.sort((x,y)=>x.a<y.a?-1:x.a>y.a?1:0);
 let best=null,base=null;
 for(let t=-1;t<=0;t++)for(let x of arr){
  let a=x.a+BigInt(t)*P,d=x.d;
  if(base&&t===0){let i=a-base.a,L=(base.d+i>d?base.d+i:d)+1n;if(!best||L<best.L)best={L,old:[i,i+base.d],new:[0n,d]}}
  if(!base||d-a<base.d-base.a)base={a,d}
 }return best
}
let want=[4,6,7,9,14,16,16,39,54,54,114,114,152,152,152,152,733,1562,2636,2636,3799,3799,3799,6359,10783,16393,16393];
for(let j=1;j<=want.length;j++){let r=find(j,want[j-1]);if(Number(r.L)!==want[j-1])throw Error('min');}
```

## Three archive routes
- [July two-detuned clearing, de-circling injection](https://github.com/eliottcassidy2000/math/commit/fb1d4ce6aba7f88debb27caf532a18ab8b96b111): here lifting the cyclic intervals turns contact into a min-plus line sweep rather than a union bound.
- [Three-color Fibonacci staircase's address-zero circle recovery](https://github.com/eliottcassidy2000/math/commit/40e04262f832940b10e7839baabaafa046b9a620): named relative phases determine the row, here gaps are row labels and circular phases are logarithmic columns; preserving names is essential.
- [March labeled lambda fails at tournament size seven, H=109/111](https://github.com/eliottcassidy2000/math/commit/62be2508392f457c9ab8eb75c0dbfa6f5f6ba94c): another case where keeping separate overlap statistics loses the joint geometry. For the Collatz board the individual migration divisibility flags lose the jointly cancelled carry, and the exact circular collision recovers it. No equivalence of the distinct tournament problem claimed.
