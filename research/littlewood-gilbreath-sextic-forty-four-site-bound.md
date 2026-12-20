# The sextic Gilbreath forcing bound drops from 48 to 44

Any strictly increasing run of 44 evaluations of a real polynomial of degree at most six on successive integers contains a **consecutive** eight-site window with a zero or repeated absolute-difference entry, starting from the seven gaps. This is an upper bound, not a claim of sharpness. The independent root budget gives 48. Here three concrete constraints (interval coverage, discrete interlacing, and a common root centroid) leave just 30 schedules, and endpoint linear inequalities rule those out exactly. For the preceding exact quintic result see [Neményi](https://github.com/eliottcassidy2000/math/blob/b909b3756aebd11842841dd6c108c4840a23adf1/research/nemenyi-gilbreath-quintic-twenty-five-site-threshold.md) and [the independent endpoint replay](https://github.com/eliottcassidy2000/math/blob/2b344082792c73a73a0bb25ce2da19b6fd898fd6/research/littlewood-gilbreath-quintic-exact-consecutive-threshold-25.md).

## 1. Cover the starts, then couple the rows

For degree exactly six, let P be the monic normalization of the second signed difference, a quartic. A window with no strict sign changes in P, ΔP, Δ²P, Δ³P either sees a signed zero on the active row (already a failing board) or has its last two sixth-difference entries equal. A strict crossing between n and n+1 in row k=0,1,2,3 spoils starts [n−l+1,n] with l=5,4,3,2. The respective budgets are 4,3,2,1 crossings, giving total length 40. Lower degrees have only the budgets 3,2,1,0 or smaller and cannot cover the 37 starts. Integer zeros may not be charged as extra discarded windows: if they hit a retained triangle, they already prove failure.

To cover all 37 starts, choose an inclusion-minimal subcover. Its intervals are not contained in each other after clipping, so both their starts and ends increase. The budget allows either the full inventory, one missing length-2 interval, or one missing length-3 interval. Any other omission costs at least four sites. All waste consists of left/right clipping or consecutive overlaps; count multiplicity exactly by summing these overlap lengths.

For any two adjacent *complete* rows, their root bins interlace: the jth child bin lies at or to the right of its jth parent bin, but strictly to the left of the next parent bin. For the quartic and cubic parents, the chosen parent root bins are separated by at least two indices (length at least four minus at most three waste; if the full inventory uses all three waste between such same-type bins, the actual separation can be one for the cubic). When bins are separated by at least two, roots have spacing greater than one and Δ has a root between r_j and r_(j+1)−1 by opposite signs at those two evaluations. When two parent bins are adjacent, the strict signs at their common integer endpoint instead give the same index inequality directly: if the two parent roots are in (n,n+1) and (n+1,n+2), then P(n) and P(n+2) have one sign and P(n+1) the other, so ΔP has a root in (n,n+1). These arguments apply separately to each pair and give all child roots by degree. The same reasoning covers quadratic parents. Rows with an omitted interval are not used for these interlace tests.

The mean of the roots of Δ^kP plus k/2 is the same for all k by comparing the top two coefficients. In each complete row, open unit bins put this common mean in a known open length-one interval. Their intersection must be nonempty.

## 2. Exact finite check

The table gives counts after valid endpoint range, interlace, and centroid tests respectively.

| Inventory | Endpoint range | Interlace | Centroid |
|--|--:|--:|--:|
| All | 3,570,840 | 3,432 | 10 |
| Omit length 3 | 2,520 | 72 | 0 |
| Omit length 2 | 12,600 | 40 | 20 |

For each surviving schedule, signed values at both ends of every listed crossing bin give linear inequalities in the four nonleading quartic coefficients. Use weak inequalities for the certificate. The feasible region, if nonempty, is bounded because all four quartic roots are forced into bounded disjoint closed unit intervals. Thus a nonempty region has a vertex from four independent active equations. The exact integer determinant replay rejects every such vertex, even with the weak signs. There are 40,832 nonsingular candidate systems for the ten full schedules.

```js
function sextic(N,omit=-1){
const W=N-7,l=[5,4,3,2],rows=[4,3,2,1]; if(omit>=0)rows[omit]--; const count=rows.reduce((a,b)=>a+b,0), def=rows.reduce((a,b,i)=>a+b*l[i],0)-W;
let total=0,inter=0,cent=0,examples=[];
function grade(o,D){
 let x=-D[0],R=[[],[],[],[]];
 for(let j=0;j<o.length;j++){
  const k=o[j],n=x+l[k]-1;
  if(n<0||n+1>=N-(k+2))return;
  R[k].push(n);x+=l[k]-D[j+1];
 }
 total++;
 for(let k=0;k<3;k++) if(k!==omit&&k+1!==omit)for(let j=0;j<R[k+1].length;j++)
   if(R[k+1][j]<R[k][j]||R[k+1][j]>=R[k][j+1])return;
 inter++;
 const means=R.map((a,k)=>k===omit?null:(12/a.length)*a.reduce((s,t)=>s+t,0)+6*k).filter(a=>a!==null);
 if(Math.max(...means)>=Math.min(...means)+12)return;
 cent++;if(examples.length<20)examples.push(R);
}
const D=[];
function material(a,n){if(a.length===count){D.push([...a,n]);return;}for(let i=0;i<=n;i++)material([...a,i],n-i);}
material([],def);
function visit(o){
 if(o.length===count){for(const d of D)grade(o,d);return;}
 for(let k=0;k<4;k++)if(rows[k]){rows[k]--;visit([...o,k]);rows[k]++;}
}
visit([]);
return {N,total,inter,cent,examples};
}
function vertex(bounds){
const H=[];
for(let k=0;k<bounds.length;k++)for(let i=0;i<bounds[k].length;i++){
 const n=bounds[k][i],s=(-1)**(k+i);
 for(const [a,t] of [[n,s],[n+1,-s]]){
  let z=[a**3,a**2,a,1,a**4];
  const coeff=[1,-1,1,-1];
  if(k){
   const minus=(u,v)=>u.map((a,i)=>a-v[i]);
   const diff=(j,x)=>j?minus(diff(j-1,x+1),diff(j-1,x)):[x**3,x**2,x,1,x**4];
   z=diff(k,a);
  }
  H.push(z.map(x=>BigInt(t*x)));
 }
}
function det(A){if(A.length===1)return A[0][0];return A[0].reduce((v,x,j)=>v+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,k)=>j!==k))),0n);}
let ct=0;
for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let k=j+1;k<H.length;k++)for(let l=k+1;l<H.length;l++){
 const rows=[H[i],H[j],H[k],H[l]];
 let d=det(rows.map(x=>x.slice(0,4)));if(d===0n)continue;ct++;
 let p=Array.from({length:4},(_,u)=>det(rows.map(h=>h.slice(0,4).map((t,j)=>u===j?-h[4]:t))));
 if(d<0n){d=-d;p=p.map(x=>-x);}
 if(H.every(h=>h.slice(0,4).reduce((s,z,j)=>s+z*p[j],h[4]*d)>=0n))return {ct,p:p.map(String),d:String(d)};
}
return {ct};
}
for(const omit of [-1,2,3]){
 const r=sextic(44,omit);
 if(r.cent!==r.examples.length)throw Error("incomplete schedule output");
 let checked=0;
 for(const b of r.examples){const z=vertex(b);checked+=z.ct;if(z.p)throw Error("feasible cover");}
 console.log(omit,r.total,r.inter,r.cent,checked);
}
```

The centroid idea distinguishes windows sharing the same polynomial from windows whose signed rows can be positioned independently. It does not use or imply any distribution theorem for actual primes.
