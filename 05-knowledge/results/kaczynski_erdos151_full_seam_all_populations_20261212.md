# The physical six-type seam has the same closed formula at every population ratio

**Proved, with a finite exact coefficient certificate.** Let the populations in order ABC, ACB, BAC, BCA, CAB, CBA be a,b,c,d,e,f, with b,c,f positive and a,d,e nonnegative integers. Set m=a+b+c+d+e+f. The minimum number of red edges in the physical frozen six-type seam is
```
m² + a + d + e + min{ bc+a min(b,c), cf+d min(c,f), bf+e min(b,f) }.
```
This removes the ratio restriction in [Gauss's full-box result](./gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md) and the two-level restriction in [Euler's physical formula](./euler_erdos151_physical_two_level_seams_all_ratios_20261212.md). One-representative sampling **without preserving the nonnegative pair condition** may still undershoot. No claim for unrestricted Erdős #151 follows from this seam theorem.

## 1. Remove negative pairs before sampling; the target pays for removal

Use the usual excess E=sum_{i<j} e(i,j), where e(i,j) is the cross red count minus two. The frozen diagonals contribute the baseline m²+a+d+e. Let L denote the displayed minimum of three expressions. The six bundled schedules from Gauss attain L: choose a minimizing singleton pair and which of its two singleton contacts to charge. Allowing zero populations simply deletes unused clones from the schedule.

If a pair of layers has e(i,j)=-1, the layers are distinct doubled types. Their own excess is -1 and every third layer pays at least +1 in its two incident excesses, by the two- and three-layer window facts used by Euler. Removing the pair lowers E by at least m−3. But it lowers L by at most the median of b,c,f: in any of the three expressions exactly one doubled type occurs; one copy of it can be lost, with coefficient the smaller of that singleton pair. Evaluate at a minimizing expression after deletion. With three positive singleton populations and two layers being removed, m−3 is strictly larger than their median. Thus each negative removal pays *strictly more* than any loss in the target. It suffices to prove the bound with no negative pairs, and no physical optimum can contain a negative pair.

## 2. The key reduction holds for arbitrary positive real weights

A one-per-type sample of a negative-free board has all its cross excess coordinates nonnegative; all same-type contributions on the physical board are nonnegative too. A missing type can be appended to a sample in the ordered-move normal form, after every existing move. Appending a whole layer gives three reds against each prior layer, so creates no negative pair. Its population weight is zero.

Cycle the names of the three parts, or reflect them and reverse the order of the moves. These operations preserve the cyclic red rule (the two reversals cancel) and the allowed bundles; they generate all six permutations of the singleton types and carry the corresponding doubles with them. Scale the smallest singleton weight to one, and write (b,c,f)=(1,y,z) with 1≤y≤z. To have balanced target L, the three doubled weights must be at least
```
a = max(0,L−y),   d = max(0,L/y−z),   e = max(0,L−z).
```
Since every excess coordinate is nonnegative, lowering the three weights to these values can only help a putative counterexample. So it is enough to bound a schedule on this lower envelope, not all six independent weight directions. Put y=1+u, z=y+v with u,v≥0.

- From L=y to z only a is active. Cross excess minus L is affine, so check both ends.
- From L=z to yz put L=z+t z(y−1), 0≤t≤1. Expand in powers of u,v with coefficients in the degree-two Bernstein basis in t.
- Above L=yz put L=yz+yt, t≥0. Use ordinary powers of u,v,t.

For each coefficient, the exact replay minimizes the weighted cross excess over only the negative-free schedules on six representatives. The underlying ordered-move DAG has 4^6 progress states. The only pair costs that could be below two are the three double-double costs; track each count capped at 2 (27 possibilities) and insist that all three caps were reached. All other checks are integer linear cost minimization on this same DAG.

## 3. Two coefficient shortfalls, and why neither is a counterexample

The replay finds only the following coefficient tests short of L:

* **Middle interval:** the u² coefficient of t(1−t) can fall short by one. This happens only if the excesses on ab,ac,af,be,ce,cf,ef are all zero. The same finite DAG with those seven excesses forced zero gives e_bc+e_bf≥4 and e_ae≥2. On v=0 write X=t y(y−1). Only b,c,f,a,e then occur, so the entire v⁰ part of cross excess minus L is at least 3y+2X²−X≥3−1/8>0. All coefficients containing v pass separately. If any of the seven excesses is positive, the original coefficient also passes. This restores exactly the missing middle interaction.
* **Last interval:** the coefficient of t at u=v=0 can fall short by one. Keep that one whole specialization as a polynomial in t: it is the two-level case with all singleton weights 1 and all doubled weights t. [Shannon's exact two-level sampling envelope](./shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) has no gap for either ordering of these two levels, so every signature passes on this entire ray. All coefficients with u or v pass separately.

Thus every negative-free sample has excess at least L. Taking expectations recovers the actual weighted cross cost: each pair of distinct physical types contributes exactly its observed average multiplied by its population product. Reinsert the removed pairs with their strict surcharge. The six explicit bundled schedules give the reverse inequality. This proves the formula for the entire physical population range in the theorem, rather than just the 64 corner rays.

## Exact replay

Run as JavaScript. Weights are coefficient vectors in the 15 unordered pairs. There is no floating-point sign or polynomial-root test; all intermediate integers are far below the exact-integer limit. The tests on the seven-edge zero face use cost 1000 on its forbidden excesses and cost 1 on the small statistic being minimized. Because excesses are nonnegative, an optimum less than 1000 has all forbidden excesses exactly zero.

```js



const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],K=[1,4,16,64,256,1024], pred=u=>(u+2)%3;
const q=r=>[...Array(r).keys()];
const states=q(4**6).map(s=>{
 let c=K.map(k=>Math.floor(s/k)%4);
 let placements=orders.map((O,i)=>O.slice(0,c[i]));
 let moves=[];
 let sing=[];
 for(let i=0;i<6;i++)if(c[i]<3){let u=orders[i][c[i]], v=placements.flatMap((L,j)=>j!==i&&L.includes(pred(u))?[j]:[]);
  moves.push([s+K[i],0,[[i,v]]]);}
 for(let u=0;u<3;u++){
  let V=c.flatMap((x,i)=>x<2&&orders[i][x]===u&&orders[i][x+1]===(u+1)%3?[i]:[]);
  for(let m=1;m<(1<<V.length);m++){
   let I=V.filter((i,j)=>m>>j&1),vs=I.map(i=>[i,placements.flatMap((L,j)=>j===i?[]:[...(L.includes(pred(u))?[j]:[]),...(L.includes(u)?[j]:[])])]);
   moves.push([s+I.reduce((z,i)=>z+2*K[i],0),I.reduce((z,i)=>z|1<<i,0),vs]);
  }
 }
 return moves;
});

const ps=q(6).flatMap(i=>q(6).filter(j=>i<j).map(j=>[i,j]));
const id=(i,j)=>ps.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const ds=[[0,3],[0,4],[3,4]].map(x=>id(...x));
const e=states.map(H=>H.map(([j,_,vs])=>[j,vs.flatMap(([i,L])=>L.map(k=>id(i,k)))]));

const D27=q(27).map(j=>[j%3,(j/3|0)%3,(j/9|0)%3]);
const E=e.map(H=>H.map(([t,a])=>{const inc=ds.map(z=>a.filter(x=>x===z).length);return [27*t,a,D27.map(v=>v.reduce((r,n,i)=>r+3**i*Math.min(2,n+inc[i]),0))];}));
function calc(w){
 const D=new Int32Array(4096*27).fill(1000000);D[0]=0;
 for(let i=0;i<4095;i++)for(const [t,p,V] of E[i]){let k=0;for(const x of p)k+=w[x];
 for(let j=0;j<27;j++){const r=t+V[j],c=D[27*i+j]+k;if(c<D[r])D[r]=c;}
 }return D.at(-1)-2*w.reduce((a,b)=>a+b,0);
}
const cv=x=>({0:x}),P=(...xs)=>{const u={};for(const x of xs)for(const k in x)u[k]=(u[k]??0)+x[k];return u;},M=(a,b)=>{const u={};for(const k in a)for(const l in b){const s=(+k)+(+l);u[s]=(u[s]??0)+a[k]*b[l];}return u;};
const neg=a=>Object.fromEntries(Object.entries(a).map(([k,v])=>[k,-v]));const u={1:1},v={10:1},t={100:1},ONE=cv(1),Z=cv(0),y=P(ONE,u),z=P(y,v),yz=M(y,z),yu=M(u,z);
const charts=[
  [[Z,ONE,y,Z,Z,z],y],
  [[v,ONE,y,Z,Z,z],z],
  [[P(v,M(t,yu)),ONE,y,M(t,yu),Z,z],P(z,M(t,yu))], // D_cf versus D_bf corrected below
  [[P(M(y,P(z,cv(-1))),M(y,t)),ONE,y,M(z,t),P(yu,M(y,t)),z],P(yz,M(y,t))]
];
// Type a corresponds bc, d to cf, e to bf. Middle uses e; tail d=(L/y-z)=t.
charts[2][0]=[P(v,M(t,yu)),ONE,y,Z,M(t,yu),z];
charts[3][0]=[P(M(y,P(z,cv(-1))),M(y,t)),ONE,y,t,P(yu,M(y,t)),z];
const result=[];
for(let j=0;j<charts.length;j++){
 const [N,L]=charts[j],W=ps.map(([a,b])=>M(N[a],N[b])),terms=[...new Set([...W.flatMap(w=>Object.keys(w)),...Object.keys(L)])].map(Number).sort((a,b)=>a-b);
 const bad=[];for(const key of terms){
   if(j===2&&key>=100)continue;
   const get=(w,k)=>j===2?[2*(w[k]??0),2*(w[k]??0)+(w[k+100]??0),2*((w[k]??0)+(w[k+100]??0)+(w[k+200]??0))]:[w[k]??0];
   for(let l=0;l<(j===2?3:1);l++){
    const w=W.map(a=>get(a,key)[l]),wL=get(L,key)[l],m=calc(w);
    if(m<wL)bad.push({key,l,m,wL,w});
   }
 }
 result.push(bad);
}
const expected=[[2,1,0,1],[100,0,0,1]], found=result.flat().map(x=>[x.key,x.l,x.m,x.wL]);
if(result[0].length||result[1].length||result[2].length!==1||result[3].length!==1||JSON.stringify(found)!==JSON.stringify(expected))throw Error("coefficient screen");
const forbid=[[0,1],[0,2],[0,5],[1,4],[2,4],[2,5],[4,5]];
function check(extra){return calc(ps.map(([i,j])=>forbid.some(([a,b])=>i===a&&j===b)?1000:+extra.some(([a,b])=>i===a&&j===b)));}
if(check([[1,2],[1,5]])!==4||check([[0,4]])!==2)throw Error("exception face");
console.log(result);

```

## Related routes

[The Bernstein slack audit](https://github.com/eliottcassidy2000/math/commit/45ed1ca5fd8324ebcdd4b3a31d69c9192aad8252) suggested keeping a whole positivity interval. [Tutte/flow deletion–contraction](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf) suggested preserving the local surcharge while taking a smaller board. [The exact trace-clock carry](https://github.com/eliottcassidy2000/math/commit/267fb54674f42bf7fcd1bdb69ce54cf55d04c165) suggested keeping only the three saturated registers rather than all pair counts.
