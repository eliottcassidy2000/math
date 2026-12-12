# The empty CRT mark as an integral comparison: exact Smith defects

[Shannon's empty mark](https://github.com/eliottcassidy2000/math/commit/8a69663a414f60e509c9045233a3fe9d36c14078) completes the spectral inverse for one symmetric occupancy profile. This note computes what it buys integrally and constructs a two-sided example where even the entire empty-mark *eigenvalue* family does not complete the integral inverse. These are mark-constant and marked-sum lattices, not a putative absolute shtuka.

Let d active marks occupy an alphabet of size L≥d. Work with positive integer occupancy weights a_i on the target and b_i on the source. Write K_L=L I_d−11ᵀ. Constant input on mark i, followed by summing rows on each output mark, gives the integral matrix
```
                M_L(a,b) = diag(a) K_L diag(b).
```
It is realized by CRT progression blocks: use common modulus L and source/target coprime paddings large enough to supply b_i and a_i distinct progressions at mark i. Before the common density normalization, clearing the row-density factor leaves entry Lδ_(i,j)−1 per cross pair. Summing over both families produces M_L. This comparison keeps specified arithmetic lattices: if instead one takes the full repeated-row matrix and allows arbitrary integral row and column subtractions, duplicate rows and columns reduce to zero and do not retain the multiplicities. The eigenvalues discussed below are of the directed marked operator, not the physical cross-board singular values.

## The exact integral formula

Let A_R=∏_(i∈R)a_i, B_C=∏_(i∈C)b_i. For equally sized k-row and k-column sets, k≥1, every minor has absolute value
```
 L^(k−1) A_R B_C times
       |L−k|     if R=C,
       1         if |R minus C|=1,
       0         otherwise.
```
For a principal submatrix, the ones vector has eigenvalue L−k and its complementary directions have eigenvalue L. If the subsets differ by one mark, subtract the unmatched all-minus-one row from every other row. The remaining k−1 rows each have their unique L in a matched column, and the unmatched entry contributes −1. Two unmatched rows would be identical before the scaling was extracted.

Taking gcds gives all determinantal divisors. Equivalently at a prime p, set u_i=v_p(a_i), v_i=v_p(b_i), t_i=u_i+v_i. Put S_j^{(i,h)} equal to the sum of the j smallest t's after omitting i,h, and S_j with no omissions. For 1≤k<d the valuation of the kth determinantal divisor is
```
 (k−1)v_p(L) + min [
     S_k + v_p(L−k),
     min_(i≠h) (u_i + v_h + S_(k−1)^(i,h))
 ].
```
The next divisor k=d has valuation (d−1)v_p(L)+v_p(L−d)+∑t_i for L>d. For L=d the last minor is zero and the rank is d−1. Consecutive differences give the Smith valuations. In particular a shifted determinant budget by itself misses the row–column near-match term, which can be decisive.

## What one empty mark restores in the one-sided lattice

Take b=(1,...,1), and let s_1|...|s_d be the Smith factors of diag(a). For any k<d and any row set R, an almost-matching column set exists. It witnesses the factor L^(k−1) A_R with no principal surcharge. Thus the Smith profile is
```
     s_1, L s_2, ..., L s_(d−1), L(L−d)s_d.
```
For L=d interpret the last entry as zero. In particular L=d+1 restores the last factor with only the universal scaling: after stripping L from positions 2,...,d, the original Smith factors are recovered at **every** prime. For [Euler's coherent refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797047452576259?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) L=dq, the same formula quantifies the extra last-factor cost L−d=d(q−1). At a fresh q not dividing d, this last surcharge is a unit. The result concerns the marked integral comparison before renormalization, not a claim that real spectral normalizations preserve Smith form.

## Even every empty-mark eigenvalue can miss the bilateral lattice

As a rational endomorphism, M_L(a,b) is similar by diag(a) to K_L diag(a_i b_i). Thus the entire characteristic-polynomial family in L knows only the pointwise products. Even if both total occupancies are fixed, a bilateral lattice can still differ. Take d=10, choose a_i=2^e_i and b_i=2^(3−e_i), and compare the exponent multisets
```
     (0,1,1,1,1,1,1,1,3,3)   versus   (0,0,0,2,2,2,2,2,2,2).
```
Both have ∑a_i=31, ∑b_i=38, and every a_i b_i=8. Their matrices have the same eigenvalues for **every** L≥10. But on the first board there is a unit off-diagonal entry where e_i=0 and e_j=3, so its first Smith factor is 1. On the second board every entry is even, and an off-diagonal entry for e_i=0,e_j=2 is −2, so its first Smith factor is 2. These facts hold for every L. The balanced totals arise from the signed count polynomial (x−1)(x−2)(2x−1), which annihilates the readings at 1,2,1/2. This is a finite exact distinction between opening a missing *spectral coordinate* and restoring the *ordered input/output comparison lattice*.

## Replay

The script exhausts all minor positions for 160 small boards, checking 13,760 minors by independent direct determinant expansion. It also checks the matched-total alias's first Smith statistic.

```js
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const det=M=>M.length===0?1n:M[0].reduce((s,t,j)=>s+(j%2?-1n:1n)*t*det(M.slice(1).map(row=>row.filter((_,h)=>h!==j))),0n);
let seed=20261212, checks=0, boards=0;
const next=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return BigInt((seed>>>8)%24+1)};
for(let d=2;d<=5;d++)for(let m=0;m<=4;m++)for(let sample=0;sample<8;sample++){
 const l=BigInt(d+m), a=Array.from({length:d},next),
 b=sample<4?Array(d).fill(1n):Array.from({length:d},next);
 const ss=Array.from({length:1<<d},(_,mask)=>a.map((_,i)=>i).filter(i=>(mask>>i)&1));
 const mat=a.map((x,i)=>b.map((y,j)=>x*y*(i===j?l-1n:-1n)));
 for(let k=1;k<=d;k++) {
  let actual=0n,expected=0n,raw=0n;
  const prod=(v,S)=>S.reduce((p,i)=>p*v[i],1n);
  for(let R of ss.filter(t=>t.length===k)){
   raw=gcd(raw,prod(a,R));
   for(let C of ss.filter(t=>t.length===k)){
    const defect=R.filter(i=>!C.includes(i)).length;
    const e=defect>1?0n:l**BigInt(k-1)*prod(a,R)*prod(b,C)*(defect?1n:l-BigInt(k));
    const x=det(R.map(i=>C.map(j=>mat[i][j])));
    if(x*x!==e*e)throw Error("minor");
    actual=gcd(actual,x);expected=gcd(expected,e);checks++;
   }
  }
  if(actual!==expected)throw Error("gcd");
  if(sample<4&&actual!==l**BigInt(k-1)*raw*(k===d?l-BigInt(d):1n))throw Error("one-sided");
 }
 boards++;
}
const v=[[0,1,1,1,1,1,1,1,3,3],[0,0,0,2,2,2,2,2,2,2]];
for(let j=0;j<2;j++){
 const a=v[j].map(e=>2n**BigInt(e)),b=v[j].map(e=>2n**BigInt(3-e));
 if(a.reduce((s,x)=>s+x,0n)!==31n||b.reduce((s,x)=>s+x,0n)!==38n)throw Error("totals");
 let g=0n;
 for(let i=0;i<10;i++)for(let h=0;h<10;h++)g=gcd(g,a[i]*b[h]*(i===h?10n:-1n));
 if(g!==BigInt(j+1))throw Error("matched-board alias");
}
console.log(boards,checks);
```
