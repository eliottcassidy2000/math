# An optimal Frobenius cut can fail at its square: the exact coherent power profile

Extend [Lagrange's one-step permutation and Frobenius edit law](https://github.com/eliottcassidy2000/math/commit/5694c5ba59195f05287944a4c3ff6969a91f2ce9) and [Ramanujan's cut-phase count](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_transport_mixed_cycle_trace_converse_20261212.md). An individually optimized cut for each power is not the same as iterating a single optimized signed transport. For the trace-one \(q=9\), degree-three Frobenius, the generator needs 12 edits: its square needs **zero** if optimized separately, but every optimal choice for the generator gives **24** disagreements at the coherent square.

## All powers without converse

Let \(\sigma\) be a vertex permutation with lengths \(l_i\), minimum \(v=\min_i v_2(l_i)\), and \(C_i\) the product of the vertex cut signs on cycle \(i\). Write \(S\) for the signed permutation operator on skew edge signs; its \(j\)-th power uses the accumulated cut, not an independently chosen cut. Among all tournament/cut pairs attaining the minimum at \(S\), the pointwise smallest coherent profile at **every** \(j\) is attained by the same canonical sign choice. Its exact value is
\[
 D(j)=\sum_{v_2(l_i)>v}\operatorname{dist}(j,l_i\mathbb Z).
\]
Here \(\operatorname{dist}(j,m\mathbb Z)\) is distance to the nearest multiple of \(m\).

For a signed orbit of length \(L\) on unordered edges, a positive transport product allows zero generator defects. If its product is negative, exactly one defect is necessary and sufficient at a generator optimum. In the latter case a length-\(j\) product differs precisely where it crosses the marked defect an odd number of times. For \(0\le j<L\) this is \(j\) starts. One whole circuit toggles the condition everywhere, and two whole circuits cancel. Thus the exact cost for this orbit is \(\operatorname{dist}(j,2L\mathbb Z)\), independent of where the defect was placed. Positive-product orbits that were repaired at the generator stay repaired forever.

For the canonical cut take all signs positive above the minimum tier; at the minimum tier use negative signs if the lengths are even, and any one common sign otherwise. Its only inconsistent orbits are the antipodal orbits of the higher even cycles, with length \(l_i/2\), which gives \(D(j)\).

To see pointwise optimality among generator-optimal cuts, recall the equality case of the one-step orbit count. Turning a higher cycle negative drops one antipodal defect but adds \(\gcd(l_i,l_k)\) defects for each lower-tier cycle \(k\). Same-tier disagreement and minimum-tier defects never offset this charge. Thus a tied negative higher cycle requires exactly one lower-tier cycle, of length \(b\) coprime to \(l_i\). For that individual cycle the defect moves from its antipodal orbit to a single cross orbit of length \(\operatorname{lcm}(b,l_i)\), a multiple of \(l_i/2\). The distance to multiples of its new doubled period cannot decrease at any \(j\). This accounts for every possible tie; all other cuts either have the canonical defect lengths or fail generator optimality.

## Comparison to a fresh cut at each power

For \(j\ge1\), \(\sigma^j\) splits the \(i\)-th cycle into \(g_i=\gcd(l_i,j)\) cycles of length \(l_i/g_i\). Its independent minimum (optimizing both tournament and cut again) is
\[
  D_{\mathrm{fresh}}(j)
    =\sum_{v_2(l_i)>\max\{v,v_2(j)\}}g_i.
\]
This follows from the single-permutation edit formula applied to the split cycles, and can be directly compared term by term. For a term in the fresh sum, the coherent contribution equals \(g_i\) exactly when \(j/g_i\equiv\pm1\bmod(l_i/g_i)\). For a higher cycle no longer in the fresh sum, its coherent contribution vanishes exactly when \(l_i\mid j\). These two conditions are necessary and sufficient for equality of the profiles at the specified power.

For \(q=9,n=3\), there are three 3-cycles and twelve 6-cycles, resulting in \(D(j)=12\operatorname{dist}(j,6\mathbb Z)\). At the square the split lengths are all odd, so \(D_{\mathrm{fresh}}(2)=0\), whereas \(D(2)=24\). Even one generator defect can cause an unbounded additive gap: use one fixed vertex and a \(2m\)-cycle with \(m\ge3\) odd, and power \(j=m-1\). All lengths after splitting are odd, but the coherent distance is \(m-1\). No starting orientation optimal at the generator can avoid it.

These are tournament edge edits under coherent signed permutation transport, not relocation distances for the Singer or Bose–Chowla marked clocks. This note does not optimize coherent paths subject to a required global converse at the generator.

## Exact replay (Node.js)

194 cycle inventories through 11 vertices; 6,540 sign-profile comparisons and 2,640 checks by literally iterating the signed action on labeled arcs.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const v2=n=>{let i=0;while(n%2===0){n/=2;i++;}return i};
const dist=(j,p)=>{const r=j%p;return Math.min(r,p-r)};
function* parts(n,k=1){
 if(!n){yield [];return;}
 for(let u=k;u<=n;u++)for(const a of parts(n-u,u))yield [u,...a];
}
function bad(L,s){
 const E=[];
 for(let i=0;i<L.length;i++){
  if(!(L[i]%2)&&(s>>i&1)===0)E.push(L[i]/2);
  for(let j=0;j<i;j++){
   const d=gcd(L[i],L[j]),u=lcm(L[i],L[j]);
   if((((s>>i&1)*(u/L[i])+(s>>j&1)*(u/L[j]))%2)!==0)
    for(let k=0;k<d;k++)E.push(u);
  }
 }
 return E;
}
function literal(L,mask){
 const N=L.reduce((a,b)=>a+b,0),P=[],c=[];
 let a=0;for(const [i,l] of L.entries()){
   for(let j=0;j<l;j++){P.push(a+(j+1)%l);c.push(j===0&&(mask>>i&1)?-1:1)}
   a+=l;
 }
 const E=[],idx=new Map;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){idx.set(N*i+j,E.length);E.push([i,j])}
 const sign=E.map(([i,j])=>c[i]*c[j]*(P[i]<P[j]?1:-1)),
   step=E.map(([i,j])=>idx.get(N*Math.min(P[i],P[j])+Math.max(P[i],P[j])));
 const T=new Int8Array(E.length);
 for(let i=0;i<E.length;i++)if(!T[i]){
  let u=i;T[u]=1;
  while(!T[step[u]]){T[step[u]]=T[u]*sign[u];u=step[u];}
 }
 let cur=T.slice();const prof=[];
 const D=2*L.reduce(lcm,1);
 for(let j=0;j<D;j++){
   prof.push(cur.reduce((s,v,i)=>s+(v!==T[i]),0));const next=cur.slice();
   for(let i=0;i<E.length;i++)next[step[i]]=cur[i]*sign[i];cur=next;
 }
 return prof;
}
let charts=0,signatureChecks=0,literalChecks=0;
for(let n=1;n<=11;n++)for(const L of parts(n)){
 const v=Math.min(...L.map(v2)), defect=L.filter(l=>v2(l)>v), D=2*L.reduce(lcm,1);
 const can=L.reduce((s,l,i)=>s|((v2(l)===v&&v>0?1:0)<<i),0);
 const ref=Array.from({length:D},(_,j)=>defect.reduce((s,l)=>s+dist(j,l),0));
 if(bad(L,can).length!==defect.length)throw Error("canonical");
 for(let m=0;m<1<<L.length;m++){
  const E=bad(L,m);
  if(E.length<defect.length)throw Error("generator");
  if(E.length!==defect.length)continue;
  for(let j=0;j<D;j++){
    if(ref[j]>E.reduce((s,l)=>s+dist(j,2*l),0))throw Error("domination");
    signatureChecks++;
  }
 }
 const test=literal(L,can);
 for(let j=0;j<D;j++){
   if(test[j]!==ref[j])throw Error("literal");
   literalChecks++;
 }
 charts++;
}
console.log({charts,signatureChecks,literalChecks});
```
