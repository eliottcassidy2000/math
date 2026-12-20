# Forty-three sites suffice for consecutive sextic Gilbreath boards

[The 44-site certificate](https://github.com/eliottcassidy2000/math/blob/99b9d038e5bf7d074bba32b581010bff06e319b3/research/littlewood-gilbreath-sextic-forty-four-site-bound.md) can be pushed one site deeper. Every strictly increasing run of 43 values of a real polynomial of degree at most six on successive integers has a consecutive eight-site subwindow whose absolute-difference board, starting with the seven gaps, contains a zero or repeated entry. This is an upper bound; sharpness and prime applications are open.

The proof retains the previous root-bin model. An eight-site window unspoiled by strict sign changes in signed orders two through five has either a zero on an active row or equal terminal sixth-order entries. Normalize the second difference to a monic quartic P when the degree is six. Strict crossings in P, ΔP, Δ²P, Δ³P yield start intervals of lengths 5,4,3,2 with multiplicities at most 4,3,2,1. Degree at most five has a smaller budget (at most 26 spoiled starts), so it cannot cover the 36 available starts.

A minimal cover needs at least 36 of its 40 potential slots. It may use the full inventory or leave out one interval of length 4, 3 or 2. Length 5 cannot be lost, nor can two intervals, because the two shortest available are 2 and 3. A minimal cover has increasing endpoints; encoding its wasted slots as left clipping, adjacent overlaps and right clipping enumerates every possible cover.

Adjacent **complete** rows have the interlace constraint from the previous proof. Even when two parent bins are adjacent integers, parent signs at the common endpoint are opposite to those at its neighbors. Thus the forward difference changes sign across the left adjacent pair, giving a child bin between the two parent bins in the required discrete order. When bins are farther apart, the child root between r_i and r_(i+1)−1 follows from opposite signs at those two real arguments. Complete rows also share a centroid after adding half the order. At an incomplete row neither of those tests is used, but we try all possible ranks of the one missing root in that row's endpoint signs. This exhausts the actual possibilities: P has all four roots in marked bins, and its child has three real simple roots, one between each pair in the discrete bin sense. If the only missing mark is a Δ²P or Δ³P root, the complete parent similarly forces all the roots of that child to be real. For Δ³P with no mark there are no sign inequalities to impose.

## Exact certificate

| Inventory | Valid endpoint range | Interlace | Centroid | Endpoint tests including missing-root rank | Nonsingular systems |
|:--|--:|--:|--:|--:|--:|
| Full | 12,383,280 | 12,012 | 96 | 96 | 392,132 |
| Omit length 4 | 3,780 | 1,260 | 18 | 54 | 141,621 |
| Omit length 3 | 25,200 | 720 | 4 | 8 | 21,792 |
| Omit length 2 | 69,300 | 220 | 108 | 108 | 302,498 |

For each endpoint test the weak sign inequalities define a bounded polyhedron in the four nonleading coefficients, since the entire quartic row is present and its four closed root bins are disjoint. If nonempty, it has a vertex from four independent active inequalities. Exactly 858,043 such systems were checked by integer determinants; none satisfies all its inequalities.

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
 cent++;examples.push(R);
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
function vertex(bounds,omit=-1,insert=-1){
const H=[];
for(let k=0;k<bounds.length;k++)for(let i=0;i<bounds[k].length;i++){
 const n=bounds[k][i],s=(-1)**(k+i+Number(k===omit&&i>=insert));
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

for(const omit of [-1,1,2,3]){
 const S=sextic(43,omit);
 if(S.cent!==S.examples.length)throw Error("incomplete centroid ledger");
 let tests=0,checked=0;
 for(const bins of S.examples)
  for(let rank=0;rank<=(omit<0?0:bins[omit].length);rank++){
   const z=vertex(bins,omit,rank);
   tests++;checked+=z.ct;if(z.p)throw Error("feasible cover");
  }
 console.log(omit,S.total,S.inter,S.cent,tests,checked);
}
```

The first obstruction to carrying this *same* bounded-vertex proof to 42 is structural: the budget then permits omitting a quartic root bin. Vieta no longer supplies compactness from the four marked parent roots, so a linear feasibility test at 42 needs a treatment of unbounded directions or an independent extra constraint. A failed root-bin cover is a polynomial board result, not a prime-consecutiveness estimate.
