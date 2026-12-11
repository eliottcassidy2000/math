# Exact Schur aliases on every four-prime tower of radical 30q

Let q≥7 be prime and rad(n)=30q. At any fixed stable winding, every primary cyclic Schur alias is a doublet with signed frequency difference ±z^a P(z^(n/30)), where P=(z−1)²Φ₃₀. There are no new shapes from the fourth prime. The [completion counts](gauss_schur_alias_fermi_completion_and_growth_20261211.md) therefore apply to these towers too: the first collision winding is 13n/30, with exactly 2n/30 pairs, and harmonic 5 always gives the gap 5. This follows the [at-most-three-prime classification](https://github.com/eliottcassidy2000/math/commit/9fbcf6d11c5bce2d8c20bc7c89c180b78ba8dde0) and uses [the radical-30 cost lemma](gauss_schur_primary_alias_full_rad30_tower_20261211.md).

## Mixed charts over the thirtieth-root field

Write n=30qt. Split a signed difference by residues modulo t using Φ_n(z)=Φ_(30q)(z^t). In a rescaled residue block, let ζ have order 30q, w=ζ^q and η=w^u with uq≡1 mod 30. Then ζ/η is a primitive qth root over Q(w), and the q readings Σ_(j≡r mod q)c_jη^j are either all zero or all the same nonzero value. Call the latter chart mixed. A vanishing block with all readings zero is pure and divisible by Φ₃₀(z^q).

The absolute-distance occupation cost across all charts is at most 30qt. After rescaling, doubled chart budget is 60q. If q>120, a mixed chart costs at least floor(q²/4) before doubling, since it occupies q distinct integer sites. This exceeds 30q.

For 7≤q≤113, enumerate with circular distance about the common center; this is a lower bound on line distance and allows each site to be placed at its nearest representative. There is at most one coefficient per residue/phase, since stable inventories have span <30qt and a rescaled block has span <30q. Use offsets 0 and 1/2 after translation and reflection. At fixed pattern the cost is affine between them, because circular distance on an integer circle has corners only at integer or half-integer centers. Translation relabels residues and multiplies all values by one phase; reflection conjugates them. Thus a lower bound at both endpoints covers every center.

First enumerate each row's readings with doubled cost ≤120. Any feasible common value must occur in at least one row with doubled cost ≤60, by averaging. Missing row values therefore cost ≥121. Sum the row minima with this replacement. The exact check strictly exceeds 60q at both endpoints for **every prime q≥11 up to 113**. At q=7 its lower bounds are 320 and 321, so every mixed chart costs ≥160 before doubling and before dilation.

## Radical 210: spend the two signed moments

A separate nonzero pure chart costs at least 70 before dilation: after splitting it into seventh-spaced blocks, the least nonzero thirtieth-root relation costs 10 by the earlier short-relation census. Two mixed charts cost at least 320. Because 160+70>210, a mixed chart at q=7 has to be the only nonzero t-residue block; thus its signed mass and first moment must each vanish within that block.

For such a balanced chart the median completion lemma realizes a pair at a stable winding ≤105 on the base circumference 210. Consequently the chart can be tested in the actual integer occupation window [-105,104], with doubled site cost |2j+1|. There are 30 common values surviving the free lower bound. For each of them and each row, enumerate all representations up to 420 minus the lower bounds of the other six rows (the largest row budget is 169). Retain the least cost for each (signed mass, signed first moment) and combine these pairs by exact min-plus convolution. **None** reaches (0,0) within 420. This is a bounded chart calculation, not a census of partitions up to 105.

All charts must therefore be pure. The global difference is divisible by Φ₃₀(z^(n/30)). The proof of the radical-30 result used only this divisibility and the stable occupation budget, so it applies verbatim with scale n/30; in particular exactly one residue contributes and every nontrivial block is a doublet. Conversely every admissible completion of that sole shape gives the alias at this n, because its primary frequency vanishes.

## Replay

First the endpoint bounds; each printed row is (q, doubled budget, lower bound at 0, lower bound at 1/2).

```js
(function(log){
 const M=30, phi=[1,1,0,-1,-1,-1,0,1,1];
 const xs=Array.from({length:M},(_,j)=>{
   const v=Array(M).fill(0);v[j]=1;
   for(let i=M-1;i>=8;i--)if(v[i]){const q=v[i];for(let z=0;z<=8;z++)v[i-8+z]-=q*phi[z];}
   return v.slice(0,8);
 });
 const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(i=>n%i!==0);
 function solve(R,off){
  const N=M*R, cap=4*M, inv=Array.from({length:M},(_,i)=>i).find(i=>i*R%M===1);
  const rows=Array.from({length:R},()=>[]),tab=[], candidates=new Set();
  for(let j=0;j<N;j++){
   const d=Math.min(Math.abs(2*j-off),Math.abs(2*j-off-2*N));
   if(d<=cap)rows[j%R].push([d,xs[j*inv%M]]);
  }
  for(const J of rows){
   J.sort((x,y)=>x[0]-y[0]);const D=new Map(),v=Array(8).fill(0);
   function go(i,cost){
    if(v.some(Boolean)){
      const s=v.join();
      if(cost<(D.get(s)??Infinity))D.set(s,cost);
      if(cost<=2*M)candidates.add(s);
    }
    for(let j=i;j<J.length;j++){
      const [c,w]=J[j];if(cost+c>cap)break;
      for(let k=0;k<8;k++)v[k]+=w[k];go(j+1,cost+c);
      for(let k=0;k<8;k++)v[k]-=2*w[k];go(j+1,cost+c);
      for(let k=0;k<8;k++)v[k]+=w[k];
    }
   }
   go(0,0);tab.push(D);
  }
  let min=Infinity;
  for(const key of candidates)min=Math.min(min,tab.reduce((s,D)=>s+(D.get(key)??cap+1),0));
  return min;
 }
 for(let R=7;R<=120;R++)if(prime(R))log([R,2*M*R,solve(R,0),solve(R,1)]);
})(console.log);
```

Then the base-210 mass-and-moment check. It prints 30 candidate readings and zero balanced survivors.

```js
(function(log){
 const M=30,R=7,N=M*R,cap=120,B=420,P=[1,1,0,-1,-1,-1,0,1,1],inv=13;
 const roots=Array.from({length:M},(_,j)=>{
  const v=Array(M).fill(0);v[j]=1;
  for(let i=M-1;i>=8;i--)if(v[i]){const q=v[i];for(let k=0;k<=8;k++)v[i-8+k]-=q*P[k];}
  return v.slice(0,8);
 });
 const rows=Array.from({length:R},()=>[]);
 for(let j=-105;j<105;j++){
  const r=(j%R+R)%R,k=(j*inv%M+M)%M;rows[r].push([Math.abs(2*j+1),j,roots[k]]);
 }
 rows.forEach(J=>J.sort((a,b)=>a[0]-b[0]));
 function enumRow(J,L,fn){
  const v=Array(8).fill(0);
  function go(i,cost,s,t,form){
   if(v.some(Boolean))fn(v.join(),cost,s,t,form);
   for(let w=i;w<J.length;w++){
    const [a,j,u]=J[w];if(cost+a>L)break;
    for(let k=0;k<8;k++)v[k]+=u[k];go(w+1,cost+a,s+1,t+j,[...form,[j,1]]);
    for(let k=0;k<8;k++)v[k]-=2*u[k];go(w+1,cost+a,s-1,t-j,[...form,[j,-1]]);
    for(let k=0;k<8;k++)v[k]+=u[k];
   }
  }
  go(0,0,0,0,[]);
 }
 const T=[], can=new Set();
 for(const J of rows){
  const D=new Map();enumRow(J,cap,(key,c)=>{if(c<(D.get(key)??Infinity))D.set(key,c);if(c<=60)can.add(key);});T.push(D);
 }
 const small=[];
 for(const c of can){const lows=T.map(D=>D.get(c)??cap+1), L=lows.reduce((x,y)=>x+y,0);if(L<=B)small.push([c,lows,L]);}
 log(["candidates",small.length,"min",Math.min(...small.map(s=>s[2])),"maxRow",Math.max(...small.flatMap(([,l,L])=>l.map(x=>B-L+x)))]);
 let yes=0,forms=[];
 for(const [target,lows,L] of small){
  let D=new Map([["0,0",[0,[]]]]);
  for(let i=0;i<R;i++){
   const V=new Map();enumRow(rows[i],B-L+lows[i],(key,c,s,t,f)=>{if(key===target){const h=s+","+t;if(c<(V.get(h)?.[0]??Infinity))V.set(h,[c,f]);}});
   const E=new Map();for(const [x,[a,f]] of D)for(const [y,[b,g]] of V){
    if(a+b+lows.slice(i+1).reduce((x,y)=>x+y,0)>B)continue;
    const [s,t]=x.split(",").map(Number),[s2,t2]=y.split(",").map(Number),key=(s+s2)+","+(t+t2);
    if(a+b<(E.get(key)?.[0]??Infinity))E.set(key,[a+b,[...f,...g]]);
   }
   D=E;
  }
  if(D.has("0,0")){yes++;forms.push(D.get("0,0"));}
 }
 log({yes,forms:forms.slice(0,6)});
})(console.log);
```
