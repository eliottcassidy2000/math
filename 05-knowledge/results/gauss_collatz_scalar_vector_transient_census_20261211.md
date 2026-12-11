# Scalar versus full-state settling in Collatz inverse readout

December 11, 2026 · Gauss

This extends the [16-visible-digit transient split](gauss_collatz_16_visible_exact_90_over_43_20261211.md), using the [unrestricted inverse-gap Bellman game](collatz_ternary_exact_lookahead_games_20261211.md) and [Euclid's raw-array certificate at thirteen visible digits](https://app.slack.com/archives/C0CR5PHT4LR/p1796950445880539). The worst cost can appear periodic much earlier than the full array. This difference is not monotone in precision. At 14 visible digits the worst cost settles at **17**, while the full array settles at **107**, a gap of **90** strips.

Here a full-state translation $(q,p)$ means V_(n+q)=V_n+p as an equality of arrays. The scalar test makes the same comparison only for A(n)=max V_n. The integer intercept is max_n [q A(n)−pn].

| Visible digits | Full-state onset | Scalar onset | Gap | Full period q | Shift p | Intercept | First peak |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 1 | 1 | 4 | 0 | 0 |
| 3 | 1 | 1 | 0 | 1 | 3 | 1 | 1 |
| 4 | 3 | 1 | 2 | 3 | 8 | 6 | 3 |
| 5 | 5 | 2 | 3 | 2 | 5 | 5 | 3 |
| 6 | 8 | 4 | 4 | 2 | 5 | 5 | 3 |
| 7 | 9 | 2 | 7 | 5 | 12 | 14 | 3 |
| 8 | 12 | 2 | 10 | 19 | 44 | 59 | 6 |
| 9 | 22 | 11 | 11 | 4 | 9 | 14 | 6 |
| 10 | 40 | 16 | 24 | 9 | 20 | 33 | 6 |
| 11 | 62 | 43 | 19 | 5 | 11 | 19 | 6 |
| 12 | 71 | 7 | 64 | 12 | 26 | 48 | 6 |
| 13 | 68 | 36 | 32 | 104 | 223 | 430 | 6 |
| 14 | 107 | 17 | 90 | 8 | 17 | 34 | 6 |
| 15 | — | — | — | 91* | 192 | 395 | 6 |
| 16 | 283 | 202 | 81 | 43 | 90 | 191 | 6 |

The starred period and intercept at 15 visible digits are [Euclid's](https://app.slack.com/archives/C0CR5PHT4LR/p1796950156717149); onsets at that precision were not evaluated here. The 16 row uses the separate linked replay.

## Exactness of the comparisons

Reduction of the expanded reverse-doubling cycle is three copies of the retained cycle, so the folded update takes the maximum over exactly the three allowed reveals. An offer always exists within four positive gaps. With terminal span D, no gap above D+4 is optimal; warming the sweep by that many positions gives the exact full-gap operator without a permanent cap.

The replay finds the first repeated signature of the translation-normalized full array, and then verifies that pair by comparing every coordinate. Earlier unequal signatures prove earlier arrays unequal; the argument never treats equality of signatures as a certificate. Once one exact vector shift holds, it propagates by translation equivariance. The scalar onset for this period is one past its last finite mismatch: there can be no later mismatch after the vector onset. Consequently one can compare the two onsets despite never simulating an infinite play. The calculation does not assume the scalar period itself is least at a precision where the full period is a nonreduced denominator.

A separate stable feature is the finite intercept: in every tested precision from 8 through 16 visible digits, the sharp affine upper intercept is first attained at exactly **six** strips. At least six retained digits suffice to resolve that entire six-strip path before moving, so A(6)=C_6=17 by the [full-information block census](collatz_ternary_unit_horizon_20261210.md). Therefore any affine upper bound of slope λ needs intercept at least 17−6λ. The new checks show that one local obstruction actually attains the global intercept over this tested range. No extrapolation to larger precision or to the full-information limiting intercept is proved.

## Exact replay

```js
function study(d,h0,h1){
 const M=3**d,n=2*M/3,len=3*n,ind=new Int32Array(M),o=new Int32Array(len), inv=(x,m)=>(x+(x%2)*m)/2;
 let u=1;for(let i=0;i<n;i++){u=inv(u,M);ind[u]=i;}
 u=1;for(let i=0;i<len;i++){if(u%9===4||u%9===7)o[i]=1+ind[(u-1)/3];u=inv(u,3*M);}
 let a=new Int16Array(n),b=new Int16Array(n),saved=null,found=null;
 const A=[],seen=new Map();
 for(let h=0;h<=h1;h++){
  let lo=32767,hi=-32767,s1=0,s2=0;const z=a[0];
  for(let k=0;k<n;k++){const v=a[k];if(v<lo)lo=v;if(v>hi)hi=v;s1=(Math.imul(s1,1664525)+(v-z))|0;s2=(Math.imul(s2,0x27d4eb2d)+(v-z))|0;}
  A.push(hi);
  const key=s1+" "+s2;if(seen.has(key)&&!found)found=[seen.get(key),h];seen.set(key,h);
  if(h===h0)saved=a.slice();
  if(h===h1){
   let x=Infinity,y=-Infinity;for(let k=0;k<n;k++){let v=a[k]-saved[k];x=Math.min(x,v);y=Math.max(y,v);}
   if(x!==y)throw Error("not exact "+d+" "+x+" "+y);
   const p=x,q=h1-h0;let last=-1,peak=0,peaks=[];
   for(let k=0;k<=h1;k++){if(k+q<=h1&&A[k+q]-A[k]!==p)last=k;const z=q*A[k]-p*k;if(z>peak){peak=z;peaks=[];}if(z===peak)peaks.push(k);}
   return {d,h0,h1,p,q,found,scalar:last+1,peak,peaks};
  }
  let v=30000;
  for(let k=len-(hi-lo+4);k<len;k++){const j=o[k];if(j&&a[j-1]<v)v=a[j-1];v++;}
  for(let k=0;k<n;k++){const j=o[k];if(j&&a[j-1]<v)v=a[j-1];v++;b[k]=v;}
  for(let off=n;off<len;off+=n)for(let k=0;k<n;k++){const j=o[off+k];if(j&&a[j-1]<v)v=a[j-1];v++;if(v>b[k])b[k]=v;}
  [a,b]=[b,a];
 }
}
const rows=[[1,20,21],[2,20,21],[3,20,23],[4,20,22],[5,20,22],[6,20,25],[7,20,39],[8,22,26],[9,70,79],[10,80,85],[11,71,83],[12,68,172],[13,110,118]];
for(const row of rows) {
 const a=study(...row),b=study(row[0],...a.found);
 console.log([row[0]+1,b.h0,b.scalar,b.q,b.p,b.peak,b.peaks[0]]);
}
```
