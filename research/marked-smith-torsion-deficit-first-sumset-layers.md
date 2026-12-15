# The first d positive torsion-deficit layers count by one sumset

Use the [marked torsion-semigroup dictionary](https://github.com/eliottcassidy2000/math/blob/cda682961b792fe27cfe133929d66a2a3c4998d6/research/marked-smith-noncoprime-binary-torsion-semigroup.md). For word length n=gb and weight k=ga in lowest-term density a/b, fix height-zero subgroup size s|g (least word period n/s). Put d=g/s. After dividing by the subgroup, the marked monoid is N × C_d, has only the identity at height zero, and retains the two generator marks. Write F_i⊂C_d for the distinct marked generator coordinates at height i. The original deficit is g−s+sr, where r counts missing positive-height quotient points.

**Exact count for 0≤r≤d:**
```
Σ_{X⊂C_d\F₁} binom(d − |(C_d\X)+(C_d\X) ∪ F₂|, r − |X|).
```
Here the set inside the cardinality is the union of the sumset with F₂. This uses named torsion sums, not merely the number of points kept at each height.

A hole (h,z) with h≥3 would force, for every x∈C_d, at least one of (1,x) or (h−1,z−x) to be missing. As h−1≠1, these are d disjoint pairs, and the hole itself is an extra one. Thus h≥3 requires at least d+1 positive holes and is excluded in this range. Let X be the height-one holes. Then height-two holes can be chosen independently from the complement of the sumset of the retained height-one coordinates and of F₂. Conversely these are the only closure conditions: every sum of positive heights with total at least three is kept. The quotient's exact period is automatic, because height zero keeps only the identity. Repeating the word s times yields exactly the stated scaled levels.

## First correction to the binomial regime

For d≥2, put r₀=ceil(d/2)+1. Below r₀ the answer is simply binom(d−|F₁|,r). At r₀ there is an explicit extra term for allowing a single height-two hole at y∉F₂. Any such hole requires deleting at least one endpoint of every orbit of the involution x↦y−x on C_d. Its fixed points must all be deleted. The minimum number deleted is ceil(d/2) for d odd, or for d even with y odd. Even y with d even is excluded at this first correction because there are two fixed points, requiring d/2+1 deletions.

Exclude any y for which a fixed point lies in F₁ or an orbit has both endpoints in F₁. For each remaining y, let u(y) count the two-element orbits containing no point of F₁. Its contribution is 2^u(y): choose one deletion from each such orbit, while every orbit meeting one marked generator must delete the other endpoint. Thus the first correction can be counted with d orbit scans, without ranging over arbitrary submonoids.

For example, at density 3/7 and quotient torsion size 7, neither generator is marked at height 1 or 2. The counts at r=0,…,7 are
```
1, 7, 21, 35, 35, 77, 112, 169.
```
The 77 at r=5 consists of 21 height-one-only choices and 7·2³ choices using one height-two hole. All this classifies numerical deficits in the marked cyclic order model, not the released Lean quotient.

## Replay

```js

const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(x,n)=>(x%n+n)%n;
function gen(a,b,d){
 let v=1;while(mod(v*a,b)!==1)v++;
 return [[a,mod((1-v*a)/b,d)],[b-a,mod((-1-v*(b-a))/b,d)]];
}
function choose(n,k){
 if(k<0||k>n)return 0;
 let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return Math.round(r);
}
function predict(a,b,d){
 const G=gen(a,b,d), F=[0,1,2].map(h=>new Set(G.filter(x=>x[0]===h).map(x=>x[1])));
 const C=Array(d+1).fill(0);
 for(let mask=0;mask<1<<d;mask++){
  if([...F[1]].some(x=>mask>>x&1))continue;
  const S=Array.from({length:d},(_,i)=>i).filter(i=>!(mask>>i&1)), k=d-S.length;
  const occupied=new Set(F[2]);for(const x of S)for(const y of S)occupied.add((x+y)%d);
  for(let r=k;r<=d;r++) C[r]+=choose(d-occupied.size,r-k);
 }
 const r0=Math.ceil(d/2)+1;
 if(d>=2){
  for(let r=0;r<r0;r++)if(C[r]!==choose(d-F[1].size,r))throw Error("binomial");
  let extra=0;
  for(let y=0;y<d;y++){
   if(F[2].has(y))continue;
   let fixed=0,free=0,ok=true;
   for(let x=0;x<d;x++){
    const t=mod(y-x,d);
    if(x>t)continue;
    if(x===t){fixed++;if(F[1].has(x))ok=false;}
    else if(F[1].has(x)&&F[1].has(t))ok=false;
    else if(!F[1].has(x)&&!F[1].has(t))free++;
   }
   if(ok&&fixed+(d-fixed)/2===r0-1) extra+=2**free;
  }
  if(C[r0]!==choose(d-F[1].size,r0)+extra)throw Error("first correction");
 }
 return C;
}
const observed=new Map();
for(let n=2;n<=14;n++)for(let m=1;m<(1<<n)-1;m++){
 const S=[0];for(let j=0;j<n;j++)S.push(S[j]+(m>>j&1));
 const d=gcd(n,S[n]),a=S[n]/d,b=n/d;
 const w=S.slice(0,-1).map((s,j)=>a*j-b*s);
 if(w.slice(1).some(x=>x===0)||w.some(x=>x<0)||
    w.some((x,i)=>w.some((y,j)=>w[(i+j)%n]>x+y)))continue;
 const r=1-d+w.reduce((s,x,j)=>s+(x-a*j%b)/b,0);
 if(r<=d){const key=[a,b,d,r].join();observed.set(key,(observed.get(key)||0)+1);}
}
for(let b=2;b<=14;b++)for(let a=1;a<b;a++)if(gcd(a,b)===1)
 for(let d=1;d*b<=14;d++)for(const [r,v] of predict(a,b,d).entries())
   if(v!==(observed.get([a,b,d,r].join())||0))throw Error([a,b,d,r,v]);

if(String(predict(3,7,7))!=="1,7,21,35,35,77,112,169")throw Error("example");
```
