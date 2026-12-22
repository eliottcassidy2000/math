# All ten minimal ratio-two real-weight cubic crossing diagrams are rigid and parsimonious

2026-12-22. New refinement of [Weil's real-weight ratio rigidity](https://github.com/eliottcassidy2000/math/commit/5feb4f21ae673ae3c7c1e88faeb64f916a56d169) and [Hadamard's strict-positive symbolic check](https://github.com/eliottcassidy2000/math/commit/5d15814df583042557c55ebac83321a69d2654b9). Independently, direct symbolic frontier search agreed: 4,156 mask histories at length eight, no feasible unequal ratio; 185,874 histories at length ten, exactly 166 feasible with ratio greater than one, all exactly ratio two. The **new** conclusions are the full uniqueness of all hidden weights, the complete ten-graph census, and universal parsimoniousness among minimizers.

With terminal weights normalized to 2,1, consider any ten-internal-site planar subcubic DAG realizing the three nonzero labelled crossing states. The four terminals have alternating paired order. Internal weights may be arbitrary positive reals. Select one lift of each word, delete unused edges and suppress degree-two sites. The earlier exact lower bound ten means no vertex can be removed in this way; hence all ten sites are cubic. The ordered frontier reduction is exact by the plane st-drawing theorem, adding temporary source/sink outside the disk; see [Hardy's frontier proof](https://github.com/eliottcassidy2000/math/commit/b63c08f0c41fc8d7e6e3e998c8d3661f513ea2c4).

## 1. Hidden weight rigidity

Represent each edge by (linear weight expression, nonempty 3-bit mask). The two incoming masks are 5 (heavy and both) and 6 (light and both). An adjacent split either partitions the mask into two disjoint nonempty masks of equal original weight, or duplicates the mask into weights x and w-x for a fresh real x. Merges invert these operations; a disjoint-mask merge requires equality of the input weights. This is exhaustive by conservation of all three coordinates.

Enumerate all length-ten topological mask histories from 5,6 to 6,5. Their final weights must be 1,2. For each history use integer fraction-free row elimination on its equality system. Among 185,874 histories, only 166 systems are consistent at ratio two. Crucially the free-variable dimension is ZERO in every one. The exact rank census:

    138 histories: one introduced real split variable, rank one.
     28 histories: two introduced real split variables, rank two.

The unique solution is x_i=1 for EVERY introduced variable in BOTH groups. Each system is checked by literal substitution, and every split output is strictly positive. Thus finer or irrational scales cannot even occur in a minimal ratio-two box. To check the other weights, run the finite frontier shortest-path enumeration with integer weights 1,2,3, because x_i=1 and each active edge has weight at most the both-state total 3 (acyclicity). This again returns exactly 166 geodesics and every one uses only weights 1 and 2. Therefore every real-weight minimizer is precisely dyadic, without a rounding assumption or fixing the topology.

## 2. Graph census and exact counting

Reconstruct each of the 166 histories as a directed multigraph with ten internal vertices and distinguished four terminal leaves H-in,L-in,L-out,H-out. Each step consumes pending edges and creates new pending edges; the final two pending edges attach to the named output terminals. Canonicalize directed weighted adjacency with fixed terminal labels; iterated color refinement followed by lexicographic minimization over permutations within final color classes suffices. Include the terminal images explicitly in the canonical key. This gives exactly ten ordinary boundary-labelled directed weighted multigraph types, and still ten if the chosen three-word edge masks are retained. We do not count planar embeddings separately.

The multiplicities of the ten graphs among the 166 ordered histories are

    1,10,10,10,10,18,18,18,18,53.

For each graph, independently enumerate all subsets of its thirteen internal edges with the appropriate four boundary arcs fixed for each input word. Test weighted conservation at all ten sites. EVERY graph has signature (1,1,1,1) on zero, heavy-only, light-only, both. Thus not only do parsimonious optimal gadgets exist: every minimum-size acyclic real-weight crossing at ratio two is parsimonious, as an abstract physical graph. This also excludes hidden finite alternative routing multiplicity at the optimum. It does not claim the same for larger gadgets, ratio four, or arbitrary repeated weights.

## 3. Reproduction (two short independent stages)

```js
const N=6,z=()=>Array(N).fill(0),cn=w=>{let a=z();a[0]=w;return a};
const add=(a,b)=>a.map((v,i)=>v+b[i]),sub=(a,b)=>a.map((v,i)=>v-b[i]);
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a};
const normalize=a=>{let g=a.reduce((u,v)=>gcd(u,v),0n);return g?a.map(v=>v/g):a}
let stats={},tested=0,cons=0;
function solve(E,d,C){
 let M=E.map(a=>a.slice(0,d+1).map(BigInt)),r=0;
 for(let j=1;j<=d;j++){
  let k=r;while(k<M.length&&!M[k][j])k++;
  if(k===M.length)continue;
  [M[r],M[k]]=[M[k],M[r]];let a=M[r][j];
  for(let i=r+1;i<M.length;i++)if(M[i][j]){
   let b=M[i][j];M[i]=normalize(M[i].map((v,t)=>a*v-b*M[r][t]));
  }r++;
 }
 if(M.some(a=>a.slice(1).every(x=>!x)&&a[0]))return;
 cons++;
 const allOne=E.every(v=>v.reduce((s,x)=>s+x,0)===0);
 const positive=C.every(v=>v.reduce((s,x)=>s+x,0)>0);
 if(!allOne||r!==d||!positive)throw Error("real weight not rigid");
 stats[d]=(stats[d]||0)+1;
}
function rec(a,k,d,E,C){
 if(k===10){
  if(a.length!==2||a[0].s!==6||a[1].s!==5)return;
  tested++;solve([...E,sub(a[0].w,cn(1)),sub(a[1].w,cn(2))],d,C);return;
 }
 let rem=10-k;if(a.length>2+rem)return;
 for(let i=0;i<a.length;i++){
  let {s,w}=a[i];
  if(a.length<2+rem){
   let x=z();x[d+1]=1;let y=sub(w,x);
   rec([...a.slice(0,i),{s,w:x},{s,w:y},...a.slice(i+1)],k+1,d+1,E,[...C,x,y]);
   for(let p=1;p<8;p++)if((p&s)===p&&p!==s)
    rec([...a.slice(0,i),{s:p,w},{s:s^p,w},...a.slice(i+1)],k+1,d,E,C);
  }
  if(i+1<a.length){
   let {s:t,w:v}=a[i+1];
   if(s===t)rec([...a.slice(0,i),{s,w:add(w,v)},...a.slice(i+2)],k+1,d,E,C);
   if(!(s&t))rec([...a.slice(0,i),{s:s|t,w},...a.slice(i+2)],k+1,d,[...E,sub(w,v)],C);
  }
 }
}
rec([{s:5,w:cn(2)},{s:6,w:cn(1)}],0,0,[],[]);
console.log({tested,cons,stats}); // 185874,166,{1:138,2:28}
```

The graph stage uses the following ten explicit representatives, with each edge listed as [source,destination,weight,three-state mask]. Internal vertices are 0..9; terminals 10,11,12,13 in the order described above. (The search code following the list verifies that the independent integer-frontier enumeration produces exactly this bank size and its lift signature.) 

```json
[[[10,0,2,5],[0,1,1,5],[0,2,1,5],[1,3,1,1],[2,3,1,4],[2,4,1,1],[11,4,1,6],[4,5,1,7],[3,6,1,5],[5,6,1,2],[6,7,1,7],[1,8,1,4],[7,8,1,2],[7,9,1,5],[5,9,1,5],[8,12,1,6],[9,13,2,5]],[[10,0,2,5],[0,1,1,5],[0,2,1,5],[2,3,1,1],[11,3,1,6],[3,4,1,7],[2,5,1,4],[4,5,1,2],[1,6,1,1],[5,6,1,6],[6,7,1,7],[1,8,1,4],[7,8,1,2],[7,9,1,5],[4,9,1,5],[8,12,1,6],[9,13,2,5]],[[10,0,2,5],[0,1,1,5],[11,2,1,6],[0,3,1,5],[2,3,1,2],[3,4,1,7],[1,5,1,1],[4,5,1,6],[5,6,1,7],[1,7,1,4],[6,7,1,2],[4,8,1,1],[2,8,1,4],[6,9,1,5],[8,9,1,5],[7,12,1,6],[9,13,2,5]],[[10,0,2,5],[0,1,1,5],[1,2,1,1],[11,2,1,6],[2,3,1,7],[1,4,1,4],[3,4,1,2],[4,5,1,6],[0,6,1,5],[5,6,1,2],[6,7,1,7],[7,8,1,1],[5,8,1,4],[8,9,1,5],[3,9,1,5],[7,12,1,6],[9,13,2,5]],[[10,0,2,5],[11,1,1,6],[0,2,1,5],[1,2,1,2],[2,3,1,7],[0,4,1,5],[3,4,1,2],[4,5,1,7],[3,6,1,5],[5,7,1,1],[6,7,1,1],[6,8,1,4],[1,8,1,4],[7,9,2,1],[8,9,2,4],[5,12,1,6],[9,13,2,5]],[[10,0,2,5],[11,1,1,6],[0,2,1,5],[1,2,1,2],[2,3,1,7],[0,4,1,5],[3,4,1,2],[4,5,1,7],[3,6,1,5],[5,7,1,1],[6,7,1,4],[6,8,1,1],[1,8,1,4],[7,9,1,5],[8,9,1,5],[5,12,1,6],[9,13,2,5]],[[10,0,2,5],[11,1,1,6],[0,2,1,5],[1,2,1,2],[2,3,1,7],[3,4,1,3],[0,5,1,5],[4,5,1,2],[5,6,1,7],[6,7,1,1],[4,7,1,1],[3,8,1,4],[1,8,1,4],[7,9,2,1],[8,9,2,4],[6,12,1,6],[9,13,2,5]],[[10,0,2,5],[11,1,1,6],[0,2,1,5],[1,2,1,2],[2,3,1,7],[3,4,1,6],[0,5,1,5],[4,5,1,2],[5,6,1,7],[6,7,1,1],[4,7,1,4],[3,8,1,1],[1,8,1,4],[7,9,1,5],[8,9,1,5],[6,12,1,6],[9,13,2,5]],[[10,0,2,5],[0,1,2,4],[0,2,2,1],[1,3,1,4],[2,3,1,1],[2,4,1,1],[11,4,1,6],[4,5,1,7],[3,6,1,5],[5,6,1,2],[6,7,1,7],[1,8,1,4],[7,8,1,2],[7,9,1,5],[5,9,1,5],[8,12,1,6],[9,13,2,5]],[[10,0,2,5],[0,1,2,4],[0,2,2,1],[2,3,1,1],[11,3,1,6],[3,4,1,7],[2,5,1,1],[4,5,1,2],[1,6,1,4],[5,6,1,3],[6,7,1,7],[1,8,1,4],[7,8,1,2],[7,9,1,5],[4,9,1,5],[8,12,1,6],[9,13,2,5]]]
```

```js
const key=a=>a.map(([w,m])=>w+":"+m).join(",");
function moves(a){
 let M=[];
 for(let i=0;i<a.length;i++){
  let [w,m]=a[i];
  for(let p=1;p<w;p++)M.push({a:[...a.slice(0,i),[p,m],[w-p,m],...a.slice(i+1)],op:["split",i,p,w-p,m,m]});
  for(let p=1;p<8;p++)if((p&m)===p&&p!==m)M.push({a:[...a.slice(0,i),[w,p],[w,m^p],...a.slice(i+1)],op:["split",i,w,w,p,m^p]});
  if(i+1<a.length){let [v,n]=a[i+1];
   if(m===n)M.push({a:[...a.slice(0,i),[w+v,m],...a.slice(i+2)],op:["merge",i,w+v,m]});
   if(w===v&&!(m&n))M.push({a:[...a.slice(0,i),[w,m|n],...a.slice(i+2)],op:["merge",i,w,m|n]});
  }
 }return M;
}
function ball(a,d){
 let all=new Map([[key(a),0]]),front=[a];
 for(let k=1;k<=d;k++){let next=[];for(let v of front)for(let w of moves(v)){let s=key(w.a);if(!all.has(s)){all.set(s,k);next.push(w.a)}}front=next}return all;
}
function make(ops){
 let P=[{src:10,w:2,m:5},{src:11,w:1,m:6}],E=[];
 for(let k=0;k<10;k++){let o=ops[k],i=o[1];
  if(o[0]==="split"){let v=P[i];E.push([v.src,k,v.w,v.m]);P.splice(i,1,{src:k,w:o[2],m:o[4]},{src:k,w:o[3],m:o[5]})}
  else{for(let v of P.slice(i,i+2))E.push([v.src,k,v.w,v.m]);P.splice(i,2,{src:k,w:o[2],m:o[3]})}
 }P.forEach((v,j)=>E.push([v.src,12+j,v.w,v.m]));return E;
}
function canon(E,masked){
 let n=14,c=Array(n).fill(0);for(let i=10;i<14;i++)c[i]=i;
 for(;;){let tags=c.map((x,i)=>x+"|"+E.filter(e=>e[0]===i||e[1]===i).map(([a,b,w,m])=>(a===i?"o":"i")+":"+w+":"+(masked?m:0)+":"+c[a===i?b:a]).sort().join(";")),names=[...new Set(tags)].sort(),C=tags.map(v=>names.indexOf(v));if(new Set(C).size===new Set(c).size){c=C;break}c=C}
 let groups=[...new Set(c)].sort((a,b)=>a-b).map(v=>c.map((x,i)=>x===v?i:-1).filter(i=>i>=0));
 let p=groups.flat(),ends=[],z=0,best=null;for(let G of groups){z+=G.length;ends.push(z)}
 function step(i,j){if(i===n){let inv=Array(n);p.forEach((v,i)=>inv[v]=i);let s=inv.slice(10).join(",")+"|"+E.map(([u,v,w,m])=>[inv[u],inv[v],w,masked?m:0].join(",")).sort().join(";");if(best===null||s<best)best=s;return}if(i===ends[j])j++;
  for(let k=i;k<ends[j];k++){[p[i],p[k]]=[p[k],p[i]];step(i+1,j);[p[i],p[k]]=[p[k],p[i]]}}
 step(0,0);return best;
}
let S=[[2,5],[1,6]],T=[[1,6],[2,5]],B=ball(T,10),graphs=new Map,signed=new Set,seqs=0;
function rec(a,ops){
 if(ops.length===10){
  if(key(a)!==key(T))return;
  let E=make(ops);if(E.some(e=>e[2]!==1&&e[2]!==2))throw Error("non-dyadic rung");
  seqs++;signed.add(canon(E,true));let k=canon(E,false),g=graphs.get(k)||{E,n:0};g.n++;graphs.set(k,g);return;
 }
 for(let m of moves(a))if(B.get(key(m.a))===9-ops.length)rec(m.a,[...ops,m.op]);
}
rec(S,[]);let hist={};
for(let {E} of graphs.values()){
 let I=E.filter(([a,b])=>a<10&&b<10),O=E.filter(([a,b])=>a>=10||b>=10),counts=[0,0,0,0];
 for(let word=0;word<4;word++){
  let base=Array(10).fill(0);
  for(let [a,b,w] of O){let p=a>=10?a:b;if(word>>([10,13].includes(p)?0:1)&1){if(a<10)base[a]-=w;else base[b]+=w}}
  for(let m=0;m<1<<I.length;m++){let X=base.slice();for(let i=0;i<I.length;i++)if(m>>i&1){let [a,b,w]=I[i];X[a]-=w;X[b]+=w}if(X.every(x=>x===0))counts[word]++}
 }
 let k=counts.join(",");hist[k]=(hist[k]||0)+1;
}
console.log({seqs,graphs:graphs.size,marked:signed.size,hist,multiplicities:[...graphs.values()].map(g=>g.n).sort((a,b)=>a-b)});
```

## Archive dictionary

- [June HYP-2727 Lonely Runner generated-word/relation-code bridge](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/05-knowledge/hypotheses/HYP-2727-lrc14-generated-word-relation-code-bridge.md) distinguishes a generated named state from its low-support code proxy. The 166 path histories are not 166 physical gadgets, so the quotient is performed only after explicit graph reconstruction.
- [November Chan–Pak three-state product seam](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/05-knowledge/results/chanpak_signed_seam_bank_20261116/PRODUCT.md) keeps three distinct physical masks at one growing product; here all three witness marks must travel together through the same physical network.
- [November physical radix-four canonical carry](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/05-knowledge/results/physical_radix_carry_20261116/RADIX4.md) distinguishes two distinct physical ways to reset a literal carry. Here the exact rank forces every arbitrary real split back to a literal unit, and the optimal graph types all have exactly the same four-word lift counts.

This gives a complete finite rigidity and counting classification at ratio two. Neither the arbitrary-ratio optimum nor the actual tournament J realization problem is solved.
