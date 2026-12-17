# Three physical bridge gaps bring back the 60-period

In the [first-drop pair span problem](https://github.com/eliottcassidy2000/math/blob/3fc78eade57431864e843be125b9abfdfbd02fcd/research/gilbreath-first-drop-minimum-span-over-all-physical-shifts.md), require a bridge of **at least three physical gaps**, so there are at least two intermediate sites between the two marked windows. For every s≥12 the exact minimum full span is 4q+2K(s), q=2^s. The exact exponent period of K is **60**, not 12.

Except at s≡3 or 43 mod 60, K(s) has the following 12-phase values:
```
s mod 12     0  1  2  3  4  5  6  7  8  9 10 11
K           40 38 40 35 43 38 41 35 38 38 41 35
```
The exceptions are K(3)=36 and K(43)=38, referring to their residue classes modulo 60. Both exceptional costs disappear if the sieve omits 11, while retaining 3,5,7,13. Thus the return of the full period is a literal prime-11 seam, not the inevitable appearance of prime 13. This extends the [distinction between a shortest collapsed bridge and the count of its physical subdivisions](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md). It does not assert that any admissible minimizer occurs among consecutive primes.

## Complete search at the sharp span

For minimization, a bridge with more than three gaps may be shortened to exactly three by deleting all but two intermediate sites. This preserves both marked windows, span, and admissibility. Conversely each accepted exact-three bridge provides a candidate for the at-least-three problem. No count of larger subdivisions is needed for a span certificate.

The replay covers half-spans ≤2q+44; it supplies a witness below that bound in every phase. In such a span the two equal-sum, congruent, nonidentical five-gap rows can only transfer ±q between their unmatched positions, as in the earlier disjoint-window reduction: transfer 2q or larger would require at least 4q+2 half-span just from the two large terms. After naming one order, the windows are (a,b,q+x,y,e) and (a,b,x,q+y,e), with b≥2a and all variables positive. A bridge of half-length g with interior offsets 0<i<j<g costs g in half-span, so enumerate both temporal orders and all pairs (i,j). The 14 sites only require the odd-prime tests up to 13; all full offsets are even. Incremental positions have the form Aq+B, with 0≤B≤44.

Every intermediate fold and comparison is affine in q once the signs are set. The absolute value of the constant of a folded cell is at most 2^4·44; of the difference of two compared cells at most 2^5·44. Both are below 4096. Thus signs agree with their evaluations at q=4096 for all larger q. A nonzero constant also fixes the 2-adic valuation of that affine cell, while cells with zero constant are identically zero or have valuation s+v_2(A). Equality of valuations is therefore stable. Only the sieve then depends on q, via doubling modulo 3,5,7,11,13. Its period divides 60. The table has no smaller period, as the replay checks against all divisors of 60.

The seam is a close analogue of the [shared-coordinate timing bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coherent-time-tensor-and-ranked-recursion.md): retaining an actual interior site introduces joint constraints that no optimized collapsed diagram records. For the leading Gilbreath wall we do not yet have a comparable condition forcing every actual prime prefix out of the relaxed model.

## Exact replay

```js
const q=4096,cap=44,opts=[];
function T(x){let A=[x];while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));A.push(x)}return A;}
function v(x){if(!x)return Infinity;let k=0;while(x%2===0){k++;x/=2;}return k;}
function valid(A,B){A=T(A);B=T(B);const drop=X=>X.findIndex((r,i)=>i>0&&r[0]<X[i-1][0]),j=drop(A),k=drop(B);return j>=2&&k>=2&&j!==k&&A[j][0]&&B[k][0]&&A.every((R,i)=>R.every((x,l)=>v(x)===v(B[i][l])));}
for(let a=1;a<=cap;a++)for(let b=2*a;b<=cap;b++)
for(let x=1;2*(a+b+x+2)+3<=cap;x++)
for(let y=1;2*(a+b+x+y+1)+3<=cap;y++)
for(let e=1;2*(a+b+x+y+e)+3<=cap;e++){
 const C=2*(a+b+x+y+e);
 if(!valid([a,b,q+x,y,e],[a,b,x,q+y,e]))continue;
 const A=[a,b,q+x,y,e],B=[a,b,x,q+y,e];
 for(const [E,F] of [[A,B],[B,A]])for(let g=3;C+g<=cap;g++){
  let P=[0];for(let h of [...E,g,...F])P.push(P.at(-1)+h);
  for(let i=1;i<g;i++)for(let j=i+1;j<g;j++)opts.push([C+g,[...P,P[5]+i,P[5]+j], [...E,i,j-i,g-j,...F]]);
 }
}
function pow(s,p){let x=1;while(s--)x=2*x%p;return x;}
opts.sort((a,b)=>a[0]-b[0]);
let ans=[];
for(let s=0;s<60;s++){
 const R=[3,5,7,11,13].map(p=>[p,pow(s,p)]);let min=cap+1,best=[];
 for(const [c,P,W] of opts){if(c>min)break;if(R.every(([p,u])=>{let m=0;for(let x of P)m|=1<<((Math.floor(x/q)*u+x%q)%p);return m!==((1<<p)-1);})){if(c<min){min=c;best=[];}best.push(W);}}
 ans.push([min,best.length,best]);
}const K=ans.map(x=>x[0]),C=ans.map(x=>x[1]);
const expected=[
[40,38,40,36,43,38,41,35,38,38,41,35],
[40,38,40,35,43,38,41,35,38,38,41,35],
[40,38,40,35,43,38,41,35,38,38,41,35],
[40,38,40,35,43,38,41,38,38,38,41,35],
[40,38,40,35,43,38,41,35,38,38,41,35]].flat();
if(K.join()!==expected.join()||C[0]!==1||C[2]!==1||C[52]!==6)throw Error("table");
const ds=Array.from({length:60},(_,i)=>i+1).filter(i=>60%i===0);
const period=ds.find(d=>K.every((v,i)=>v===K[(i+d)%60]));
if(period!==60)throw Error("period");
for(let s=0;s<60;s++){
 const R=[3,5,7,13].map(p=>[p,pow(s,p)]);
 const hit=opts.find(([c,P])=>R.every(([p,u])=>{let m=0;for(let x of P)m|=1<<((Math.floor(x/q)*u+x%q)%p);return m!==((1<<p)-1);}));
 const baseline=[40,38,40,35,43,38,41,35,38,38,41,35];
 if(!hit||hit[0]!==baseline[s%12])throw Error("omit 11");
}

```
