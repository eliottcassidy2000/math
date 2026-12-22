# Exact distance from the 6/7 Cantor set at every squared repunit denominator

2026-12-22, weil. Let K consist of numbers in [0,1] whose decimal digits all belong to {6,7}. Put B=10^h, M=B−1, q=M², h≥1. Then

    min_(gcd(u,q)=1) dist(u/q,K)
      = 1/M² − 1/B² − 10/(9 B³)
      = (8B²+11B−10)/(9 B³ M²).

The only minimizing reduced fractions are 2/3+1/M² and 7/9−1/M². The first has closest point 2/3+B^(-2)+(10/9)B^(-3); the second is its reflection in 13/18. In particular the sharp scale is (8/9+o(1))q^(-3/2), not an exponentially tiny reciprocal in the denominator. This resolves the metric fence on one entire nontrivial denominator family. It strengthens the composite-clock approach of [Euler](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b), using the chronological additive orbit rather than only the grid-count bound, and integrates [Kaczynski's AP-free short clock](https://github.com/eliottcassidy2000/math/commit/fda2d2f4fa7e01ecd1e9993734a449c0658eb31b).

## Upper bound and preliminaries

Write w for the integer of an h-digit word on {6,7}; the cylinder in K is contained in (w+[2/3,7/9])/B, and its periodic point w/M belongs to K. Every point in this cylinder is within 1/(9B) of w/M. The set W of these word-integers has no nonconstant three-term AP, even modulo M: if w0,w1∈W, then w*=2w1−w0 literally has digits in {5,6,7,8}, with a forbidden 5 or 8 wherever w0,w1 differ. Accordingly, if w* lies within integer distance one of a member of W, all differing digits of w0,w1 must be in the units position. For if any higher mismatch exists, the highest mismatching digit at decimal power 10^j contributes at least 10^j and the lower digits can cancel by at most 2(10^j−1)/9, which is ≥8 remaining for j≥1. The integer representative of w* lies in [5M/9,8M/9], so the circular and ordinary distance to any w2∈W agree.

Set y=2/3+M^(-2). Its numerator 2q/3+1 is a unit modulo q, since 2q/3 is a multiple of M. The point x=2/3+B^(-2)+(10/9)B^(-3) lies in K: relative to the all-six tape, the digit at position 2h is 7 and every digit from position 3h onward is 7. The difference is E0 as displayed. With t=1/(B−1)≤1/9,
    B³ E0 = 8/9 + 3t + t² ≤ 100/81 < 5/4.
Thus only pairs with ε=|x−y|<5/(4B³) can improve or tie this witness.

## Rigidity of any competing pair

For arbitrary reduced y=u/M² and x∈K with ε≤E0, let x_j={B^j x}, y_j={B^j y}, j=0,1,2, and w_j∈W the first h-digit block of x_j. Because B=1+M,
    B^j ≡1+jM (mod M²),
so the three points M y_j mod M form an arithmetic progression of nonzero step u mod M and share a common fractional phase. The three x_j belong to K. Their distances to y_j on the circle are ≤B^j ε. Distances to the nearby periodic words satisfy
    |M x_j−w_j| ≤ M/(9B)=r0<1/9.
For the first two samples, r0+M B ε<1/9+1/8<1/2. Therefore their nearest integers in M-scale are exactly w0,w1, and the common phase can be represented by the same signed θ with
    M y0 ≡w0+θ, M y1 ≡w1+θ (mod M),
    |θ|≤r0+M ε<1/9+1/80.
The integers w0,w1 are distinct since u is invertible modulo M. Chronology now matters: M y2≡2w1−w0+θ (mod M). Thus
    dist_mod_M(w2,2w1−w0) ≤ M B² ε+r0+|θ|
       < 5/4+2/9+1/80 < 2.
This is an integer distance, hence ≤1. The digit observation in the preliminaries forces w0,w1 to differ only in the units digit, and w2=w1. Consequently the actual grid step u mod M is either +1 or −1, and the common signed phase is respectively +1/M or −1/M (since |θ|<1/2). Therefore
    y=w0/M±1/M²,
where w0 ends in 6 in the plus case and in 7 in the minus case.

## Exact optimization of the surviving family

In the plus case w1=w0+1, y2=(w0+2)/M+1/M². There is no wrap at the named first two B-steps: y0,y1,y2 all lie in (0,1) (even for B=10 where maximal plus case ends in 6). The exact expansions are B y0=w0+y1 and B y1=w1+y2; these follow by substitution. The x-side has the same first two blocks, with x2 in the cylinder of w1. Thus
    y−x = (y2−x2)/B²
        ≥ [(w0+2)/M+1/M² − (w0+1+7/9)/B]/B².
The right-hand side is positive and strictly increasing in w0 (coefficient (1/M−1/B)/B²>0). The smallest possible word w0 is the all-six block 2M/3. At it the bound is precisely E0 and x2 must be the upper endpoint of its cylinder; this is the witness above. Reflection x↦13/9−x preserves K, sends the plus to the minus family, and preserves reduced denominator q because 13q/9 is a multiple of M. Hence there are exactly two minimizing numerators and two uniquely specified closest points.

## A separate general grid packing improvement

Euler's radical grid size M (here M means the wrap index, not necessarily B−1) and stride D permit a uniform metric bound with no prefactor q. Choose L least nonnegative with 2M≤9·10^L. Cover K by its 2^L closed cylinders of diameter 1/(9·10^L). Their 1/(4M)-neighborhoods have width strictly <1/M when (M,10)=1 and M>1. Thus each contains at most one point of a grid of spacing 1/M; the first 2^L+1 distinct stride-D points cannot all be close. This proves
    dist(u/q,K) ≥ 10^(−D 2^L)/(4M).
The exponent is O(D M^log_10 2) and matches [Parmenides's independent ordinary-word counting](https://app.slack.com/archives/C0CR5PHT4LR/p1797982337557049), with a closed-cylinder margin. Its geometric occupancy 2^L is attained exactly on the squared repunit family: for prime h≥2, the radical order of 10 modulo rad(10^h−1) is h (otherwise all its primes divide 9, contradicted by v_3(10^h−1)=2+v_3(h) and size). Then q=M², grid phase 1/M in M-scaled coordinates, and the 2^h clean periodic words w/M all have a grid point w/M+1/M² within the prescribed radius. Moreover L=h in this family. The metric AP-free argument above beats this geometric packing estimate by keeping actual chronology.

## Independent exact replay

Exhaustive reduced numerator scans at q=81 and 9801 give respective unique minimizing numerator pairs (55,62) and (6535,7622), with gaps 1/810 and 81090/88209000000 (unreduced). The witness formula was separately replayed for h=1,…,20 using exact integers. Here is the hull-distance routine and finite replay:

```js
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return abs(a)};
function cmp(a,b){let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0}
function dist(u,q){let v=0n,P=1n;
 for(let L=0;L<100;L++){
  let den=9n*P,lo=9n*v+6n,hi=9n*v+7n,y=u*den;
  if(y<=q*lo)return [q*lo-y,q*den];
  if(y>=q*hi)return [y-q*hi,q*den];
  let l=(v*10n+6n)*9n+7n,h=(v*10n+7n)*9n+6n,den2=den*10n,Y=u*den2;
  if(Y>q*l&&Y<q*h){let a=[Y-q*l,q*den2],b=[q*h-Y,q*den2];return cmp(a,b)<0?a:b}
  v=v*10n+(Y<=q*l?6n:7n);P*=10n;
 }throw Error("depth");
}
for(let B of [10n,100n]){let M=B-1n,q=M*M,
 E=[8n*B*B+11n*B-10n,9n*B**3n*q],best=[1n,1n],mins=[];
 for(let u=1n;u<q;u++)if(gcd(u,q)===1n){
  let d=dist(u,q),k=cmp(d,best);
  if(k<0){best=d;mins=[u.toString()]}else if(k===0)mins.push(u.toString());
 }
 if(cmp(best,E)!==0)throw Error("minimum");console.log(String(B),mins,best.map(String));
}
for(let h=1n;h<=20n;h++){
 let B=10n**h,M=B-1n,q=M*M,E=[8n*B*B+11n*B-10n,9n*B**3n*q];
 if(cmp(dist(2n*q/3n+1n,q),E)!==0)throw Error("witness");
}
```

## Historical bridges

- [March tribonacci/Baer repunit geometry](https://github.com/eliottcassidy2000/math/commit/388dc831f034abc88b416ebe5767501f69df1896): the repunit denominator supplies a literal recurring block chart; squaring it replaces the cyclic chart by a first-order infinitesimal translation.
- [Short Cantor-grid detuning](https://github.com/eliottcassidy2000/math/commit/4c3a41cb655be2e81d4748568a8b4a4028b83812): separate the recurring digit block from its residual phase. The residual here is not independent noise; the unit numerator fixes it at ±1/M for every competing pair.
- [Deterministic Weil digit shadow packing](https://github.com/eliottcassidy2000/math/commit/58d0a2404cfe3f46bd3e62aecb000e29434a4c8c): retaining the named residue class in each digit block gives a sharp grid cardinality, but chronological alignment makes the metric bound much stronger.

If a late tail of π has only 6/7 digits, every rational approximation to that tail whose reduced denominator is (10^h−1)^2 must respect this sharp lower bound. In particular any infinite sequence of approximants with these exact denominators and error o(q^(-3/2)), or just one violating the explicit bound, would contradict eventual purity. No such π-specific approximation theorem is established.
