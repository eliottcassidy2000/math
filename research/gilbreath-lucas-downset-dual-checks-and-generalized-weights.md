# Exact dual of the unequal-downset Lucas pending code

The [generalized fault weights](gilbreath-lucas-downsets-all-generalized-fault-weights.md) price hidden pending directions. The dual asks a different question: which parity checks on the actual retained physical cells vanish on every pending output? For downset reads the answer is another Lucas-type carrier, with local coefficient duals and each low cube reflected. No orthogonalization of the full physical matrix is required.

Let A be the high-block index set, let D_a be the retained downset of low addresses in block a, and let C_s⊆F₂^A be the coefficient space for the primal monomial f_s(t)=[s⊆t]. Consider the physical code formed by all independent choices of v_s∈C_s and restriction to t∈D_a. Define B_s={a:s∈D_a} and
```
K_s = C_s^perp ∩ {u : supp(u)⊆B_s}.
```
The physical dual consists exactly of the independently choosable sums of u_s(a) g_s(t), u_s∈K_s, where g_s(t)=[t⊆s]. Equivalently, reflect every low cube by complement of t and use ordinary squarefree monomials at the complementary addresses. Notice the **shortening**, not just puncturing, of C_s^perp.

Proof: on a full cube the f_s and g_s are dual bases, since the number of t lying between s and j is 1 modulo 2 exactly when s=j. Extend a physical check by zero at all missing cells. It is orthogonal to the punctured primal array iff its coefficient at g_s lies in C_s^perp for every s. In block a the coefficient at g_s is the XOR over t⊇s of the extended check values, by duality. If s is absent from D_a then all its supersets are absent too, so this coefficient is zero. Conversely, if s∈D_a then the whole support of g_s is read. That proves both directions and independence. A hole in an otherwise retained downset need not preserve this separation: if just t=1 is read in a one-bit cube, zero at t=0 means the coefficients of g_0 and g_1 agree, rather than each being independently retained or discarded.

The exact dual distance (smallest support of a nonzero checksum) is
```
min_s 2^|s| d(K_s),
```
with the zero code skipped. Reflect the cubes and apply the [full-cube distance formula](ramanujan-gilbreath-aligned-pascal-mixed-erasure-distance.md) to the shortened component spaces. Every coordinate filled with zero during extension stays zero, so full-cube and physical weights coincide. In fact the generalized dual weight of dimension k is the minimum, over W_s⊆K_s of total dimension k, of
```
sum_a | union_(s: a in supp(W_s)) {t:t⊆s} |.
```
This is the full-cube version of the cited generalized-weight theorem after reflection. It tells when several independent checksum directions can reuse the same physical cells, as opposed to finding short checks one by one. The shortening is a genuine gluing constraint: projecting allowed check vectors onto surviving high coordinates without first imposing zeros at missing blocks can create spurious checks. These results are for the linear pending-output carrier before nonlinear prime-wheel filtering.

The replay compares the explicit dual with direct orthogonality over all physical check vectors in 400 small unequal-downset instances. It also checks the shortest-check formula.

```js
const n=(()=>{
const wt=x=>x.toString(2).split('1').length-1;
const dot=(a,b)=>wt(a&b)%2;
function span(g){let S=new Set([0]);for(const x of g)for(const y of [...S])S.add(x^y);return [...S];}
let seed=17,tests=0;const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let c=0;c<400;c++){
 const b=c%3,L=1<<b,m=1+((rand()>>>16)%3),D=[],C=[],pts=[];
 for(let a=0;a<m;a++){
  let U=rand()>>>24;D[a]=Array.from({length:L},(_,s)=>s).filter(s=>Array.from({length:L},(_,t)=>t).some(t=>(U>>t&1)&&((s&t)===s)));
  for(const t of D[a])pts.push([a,t]);
 }
 for(let s=0;s<L;s++)C[s]=[rand()>>>(32-m),rand()>>>(32-m)].filter(g=>g);
 const g=p=>pts.reduce((mask,[a,t],i)=>mask|(+p(a,t)<<i),0);
 const primal=C.flatMap((B,s)=>B.map(v=>g((a,t)=>(v>>a&1)&&((s&t)===s))));
 let dual=[],mind=Infinity;
 for(let s=0;s<L;s++)for(let v=1;v<1<<m;v++){
  if(C[s].some(x=>dot(x,v))||D.some((A,a)=>(v>>a&1)&&!A.includes(s))) continue;
  dual.push(g((a,t)=>(v>>a&1)&&((s&t)===t)));
  mind=Math.min(mind,(2**wt(s))*wt(v));
 }
 const expected=[];for(let v=0;v<1<<pts.length;v++)if(primal.every(a=>!dot(a,v)))expected.push(v);
 const got=span(dual).sort((a,b)=>a-b);
 if(got.join()!==expected.join()||Math.min(Infinity,...expected.slice(1).map(wt))!==mind)throw Error(c);
 tests++;
}
return tests;
})();
if(n!==400)throw Error(n);
```
