# Exact noisy raw-count budget for the main collar and a satellite descent

Use the depth-172 row around rank k=10,655,463, prime 191,913,031. For the main packet at offsets +40…+65 use the [known 13-switch palette](https://github.com/eliottcassidy2000/math/blob/b652a45fc7ce70f27dfb53b4ab8de3d7722c2a10/research/nemenyi_gilbreath_248_gap_collar_slide_and_one_bit_descendant_strip.md). Its cap-four breach somewhere at depths 190–196 occurs exactly when the switches at +44,+48,+50 are all off. For the first [satellite descent](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md) at +98, the heights at depths 173 and 174 are both six minus the base height at +98, equal to four on the actual row. Allow +95,+98,+108 to toggle between zero and four as well. We ask for the pair of marked verdicts: main breach, first satellite descent safe on the reference. This is not the full horizontal-panel report, the pair of exact cooling dates, or a new shallow baseline check.

**Result.** At distance D=2e+s+1 the exact number of fixed ordinary contiguous sums certifying that reference pair is **ceil(5D/2)** (e bad replies and s erasures). In particular: three clean, five with one erasure, eight with one lie. Three is also the clean adaptive worst-case decision price.

## Five comparisons cover the lower bound

Restrict to six allowed switches at offsets 44,46,48,50,52,98, with signed changes (+,+,−,−,+,−) in units of four. Compare the genuine row to five alternative rows obtained by flipping
```
{44}, {46,48}, {50,52}, {98}, {52,98}.
```
Each changes at least one of the marked verdicts. Any interval sum distinguishes at most two of these five comparisons. To see this, restrict its support to the ordered six marked positions. It becomes one of 21 subintervals (or the empty set). The signed sums against the five comparators have at most two nonzero entries in each case, as verified below. This includes queries spanning both packets. Hence D separations of each alternative require at least ceil(5D/2) queries. For the adaptive clean lower bound, use the query path on the actual replies: the same five comparators must all be excluded along it.

## Matching bank on the full palette

At distance two read [44,46], [44,50], [48,50], and two copies of [98,98]. In units of four, the changes of the first three readings from the actual report are (t,t−v,−v), where t counts the two upward switches at 44 and 46 and v counts the downward switches at 48 and 50. None of the other allowed switches is in those intervals. If the early verdict changes, (t,v) is nonzero, so at least two answers change. If the late verdict changes, two copies of the singleton answer change.

Repeat this bank floor(D/2) times. For odd D add [44,44], [48,50], and [98,98]. This clean trio also decides both verdicts on all alternatives, but the protected claim is a positive reference certificate: the even bank is not required to decode all nonreference verdict patterns. Distance from the actual reply word to every wrong-pair word is what gives the fault guarantee. The proof resembles [the five-witness bound for the joint main-window report](https://github.com/eliottcassidy2000/math/blob/d25b6ac769b56036d441fa1b5100c57db0bfd12a/research/weil_gilbreath_mixed_collar_raw_counts_exact_noisy_price.md), but the extra nuisance site +52 is what allows a dual witness to couple the early and satellite regions in this smaller two-verdict problem. The [larger joint horizontal-panel observer](https://github.com/eliottcassidy2000/math/blob/089a2a8ed246d018522a3fee4aa6f4d83057f3ee/research/gilbreath_248_main_and_satellite_joint_four_interval_reads.md) asks for a different output.

```js


const S=191904001,T=191916001,p=[];
for(let x=S;x<=T;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const k=p.indexOf(191913031);if(p[k-1]!==191912783)throw Error('gap');
function row(lo,hi,dep){let A=p.slice(k+lo-dep,k+hi+1);for(let j=0;j<dep;j++)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A;}
function apex(A){while(A.length>1)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A[0];}


const B=[44,46,48,50,52,98],sgn=[1,1,-1,-1,1,-1],diff=[1,6,24,32,48];
const base=row(20,120,172),target=45;
if(B.some((i,j)=>base[i-20]!==2-2*sgn[j]))throw Error("wrong marks");
const count=(l,r,m)=>B.reduce((s,i,j)=>s+((m>>j&1)&&l<=i&&i<=r?sgn[j]:0),0);
for(let i=0;i<6;i++)for(let j=i;j<6;j++)
 if(diff.filter(m=>count(B[i],B[j],m)).length>2)throw Error("dual");
for(let D=1;D<=10;D++){
 const Q=[];for(let j=0;j<(D>>1);j++)Q.push([44,46],[44,50],[48,50],[98,98],[98,98]);
 if(D&1)Q.push([44,44],[48,50],[98,98]);
 if(Q.length!==Math.ceil(5*D/2))throw Error("length");
 for(let m=1;m<64;m++)if((m&target)&&Q.filter(([l,r])=>count(l,r,m)).length<D)throw Error("distance");
}
for(let m=0;m<64;m++){
 let A=base.slice();for(let i=0;i<6;i++)if(m>>i&1)A[B[i]-20]=4-A[B[i]-20];
 for(let j=0;j<=24;j++){
  if(j===1||j===2)if((A[98-20-j]>4)!==!!(m&32))throw Error("descent");
  if(j>=18&&((Math.max(...A.slice(20,46-j))>4)!==!(m&13)))throw Error("collar");
  A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));
 }
}
console.log({collisionPairs:5,contiguousTypes:21,verifiedExpensiveMasks:64});

```
