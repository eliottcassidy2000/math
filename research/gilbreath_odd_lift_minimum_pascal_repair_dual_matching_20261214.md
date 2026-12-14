# Odd-prime lift: the least correction to flat Pascal is a dual matching

[Fermat's signed diamond test](https://github.com/eliottcassidy2000/math/blob/dacede5493ca5f1d342cbc0c5b9e8e464fa8e373/research/fermat_gilbreath_odd_prime_lift_and_signed_diamond_curvature_20261214.md) characterizes when vertex re-signing makes the lifted transport flat. Here is the exact *cost* when that is impossible. This is a finite marked transfer result, not evidence that prime signs have a small repair.

## Exact weighted repair, with the exterior face included
On the planar causal cone compare the signed edge coefficients to those of the flat difference rule (−1,+1), so the relative edge labels are ±1. Let T contain each bounded diamond whose relative product is −1, and include the exterior face exactly when needed to make the number of marked faces even. Fix any nonnegative edge costs. The minimum total cost of negatively labeled edges after arbitrary vertex sign gauges equals the cost of a minimum T-join in the planar dual; equivalently, pair the marked faces at minimum total shortest-path distance in the weighted dual.

Indeed a sign gauge changes the negative edge set by a primal cut. Two edge sets have the same face products iff their difference has even intersection with all face boundaries, hence all cycles, hence is a cut: integrate its parity from one spanning-tree root to see this explicitly. In the dual the negative labels have odd incidence exactly at T. Primal bridges give dual loops and can be dropped at nonnegative cost. Any feasible dual edge set decomposes into paths pairing T and closed walks, so its cost is at least the minimum pairing cost. Conversely XOR the chosen shortest paths to obtain an admissible T-join of no greater cost. This proves equality including boundary exit costs; a path to the outer face is not inherently free.

## Aim the repair at a specific source-to-wall read
Fix a source and a target. Give each edge cost equal to the number of ordinary causal paths between the two that traverse that edge, a product of two binomial coefficients. All flat path terms between fixed sites have the same endpoint sign. After gauge, a path receives the opposite sign iff it crosses an odd number of negatively labeled edges in the repair set F. Thus the exact corrected coefficient, up to the chosen endpoint sign, is the ordinary signed binomial coefficient minus twice its common sign times the number of paths crossing F an odd number of times. In particular its absolute error is at most twice the minimum weighted pairing cost. A repair outside the causal corridor costs zero; the weighted problem measures only the chosen wall read. Multiple target reads can be priced with a weighted sum of their path-through costs.

For a sparse repair one can avoid path enumeration entirely. Propagate with the flat difference operator and treat a repaired edge u→v as an additional source at v of −2 times its flat coefficient times the *current* value at u, after the chosen vertex sign gauges. Superposition of ordinary signed Pascal kernels then gives the exact causal recursion, including interference between the repairs and the original reversal sources. This is an identity also modulo odd p; it explains why a mod-p zero of the flat binomial is not stable under even a sparse correction. For p=2 the corrective sources vanish.

## Exact finite replay
The replay compares weighted dual pairing against all vertex gauges on 750 small positive integer tapes. For Fermat's actual-prime counterexample, both top half-gap tapes (3,2,24,9,7) and (3,2,6,9,7) have four negative diamonds, and the optimal unweighted repair is three edges in each. This checks the repair on the tapes from his established prime fixture, not a new census of prime signs.

```js
function setup(top){
 let a=top.slice(),V=[],E=[],D=[];
 const n=a.length;
 for(let t=0;t<n;t++)V.push(Array.from({length:n-t},(_,i)=>t*n-t*(t-1)/2+i));
 for(let t=0;t+1<n;t++){
   let b=a.slice(1).map((x,i)=>x-a[i]);
   b.forEach((x,i)=>{const s=x<0?1:0;E.push({a:V[t][i],b:V[t+1][i],s},{a:V[t][i+1],b:V[t+1][i],s});});
   a=b.map(Math.abs);
 }
 const idx=new Map(E.map((e,i)=>[e.a+':'+e.b,i]));
 for(let t=0;t+2<n;t++)for(let i=0;i<n-t-2;i++){
  const v=V[t][i+1],l=V[t+1][i],r=V[t+1][i+1],w=V[t+2][i];
  D.push([[v,l],[v,r],[l,w],[r,w]].map(([a,b])=>idx.get(a+':'+b)));
 }
 return {V,E,D};
}
function score(G,w){
 const {V,E,D}=G,Z=D.length,A=Array.from({length:Z+1},()=>[]),terms=[];
 for(let i=0;i<E.length;i++){const f=[];D.forEach((z,j)=>{if(z.includes(i))f.push(j)});if(!f.length)continue;if(f.length===1)f.push(Z);
  A[f[0]].push([f[1],w[i]]);A[f[1]].push([f[0],w[i]]);
 }
 D.forEach((x,i)=>{if(x.reduce((a,j)=>a^E[j].s,0))terms.push(i)});if(terms.length%2)terms.push(Z);
 const dist=terms.map(a=>{const d=A.map(()=>Infinity),s=new Set();d[a]=0;
  for(let k=0;k<A.length;k++){let i=d.reduce((i,v,j)=>!s.has(j)&&(i<0||v<d[i])?j:i,-1);if(i<0)break;s.add(i);for(const [j,c] of A[i])d[j]=Math.min(d[j],d[i]+c);}
 return terms.map(j=>d[j])});
 function solve(m){if(!m)return 0;let l=31-Math.clz32(m&-m);m^=1<<l;let best=Infinity;for(let j=0;j<terms.length;j++)if(m>>j&1)best=Math.min(best,dist[l][j]+solve(m^(1<<j)));return best;}
 let g=Infinity, nv=V.flat().length;
 for(let x=0;x<1<<(nv-1);x++){let tot=0;for(let i=0;i<E.length;i++){const {a,b,s}=E[i];tot+=w[i]*(s^((x>>a)&1)^((x>>b)&1));}g=Math.min(g,tot);}
 const t=solve((1<<terms.length)-1);if(t!==g)throw Error([t,g]);return {negative:terms.filter(x=>x!==Z).length,minimum:t};
}
const known=[[3,2,24,9,7],[3,2,6,9,7]].map(a=>{const g=setup(a);return score(g,g.E.map(()=>1));});
let checks=0;for(let n=3;n<=4;n++)for(let z=0;z<5**n;z++){
 const a=Array.from({length:n},(_,i)=>1+Math.floor(z/5**i)%5);const g=setup(a);
 score(g,g.E.map((_,i)=>1+(17*i+z)%7));checks++;
}
console.log({checks,known});
```
