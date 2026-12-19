# A switch keeps the full roughness complex but changes the phase law

The [five-block forbidden-core question](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) has [genuine triple conflicts](https://github.com/eliottcassidy2000/math/blob/9d89de28381bfd8c2cb158053e566c4fb8c23bca/research/gilbreath-five-roughness-minimal-forbidden-triples.md). There is a different separation on that same actual five-block corpus: two switch variants have the **same entire unweighted roughness complex**, but their weighted residue-phase laws differ.

Take starts (0, 909549630990, 1203362940780, 1782958217040, 5261140146388) and tape types (A,A,A,A,C) or (A,A,A,B,C). Both have guard cap 179. The cutoff-79 universe after forced residues has 19 holes in both cases. Switching A to B moves the sole differing universe site from block-four offset 84 to offset 80; it is isolated in the conflict complex on either side. All nonisolated sites and conflicts are unchanged:
- pairs: (2,190) with (5,200), and (3,162) with (5,200), witnessed by prime 53;
- triples: (2,58) and (2,142) together with either (5,42) or (5,200), witnessed by prime 79.

A roughness subset here asks that just the specified holes, together with the prime marks, remain admissible; no requirement is placed on the other holes for this complex. There are thirteen isolated sites and the remaining six have unweighted independence polynomial 1+6z+13z²+11z³+3z⁴, so the full polynomial is that factor times (1+z)^13. This includes three largest sets of size 17 in both variants.

Now draw one safe residue uniformly and independently at each prime through 79, and count how many of the 19 holes the whole low wheel actually leaves rough. The *integer phase count polynomials* are
```
A on block 4: z^13 (6+5z+5z²+5z³+3z⁴),    total 24 phases
B on block 4: z^14 (1+3z+5z²+3z³),         total 12 phases
```
The B variant stochastically leaves more holes rough: its normalized cumulative probabilities are strictly smaller at each count 13 through 16. This is a finite comparison at the common wheel, not a claim about ordering after later primes or about actual prime windows.

The B count is **not Poisson-binomial**. After removing the deterministic factor z^14, the derivative of the remaining cubic is 3+10z+9z², positive on the real line since its discriminant is −8. The cubic thus has just one real root and two nonreal roots, whereas the count of independent Bernoulli variables has a product of real-rooted linear factors. This complements the [two-hole toy counterexample](https://github.com/eliottcassidy2000/abstract-structures/blob/83cc0bd0b5d8d00fc2d6aa00385b8423be4f1e68/abstract-concepts/prime-wheel-poisson-binomial-fails-without-low-phase-conditioning.md) inside the actual finite Gilbreath packing corpus; it does not concern observed prime occurrences.

## Exact replay

For any prime p, let safe residues be the ones not occupied by a mark. An inclusion-minimal subset filling that prime selects exactly one hole from each safe residue. Generate this product of fibers for every p up to the size of the tuple and discard strict supersets across primes. This tests the complex. Separately count the multiplicity of every attainable union of covered hole masks on the small wheel, then bin by the size of the complement. The two operations are deliberately different.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const starts=[0,909549630990,1203362940780,1782958217040,5261140146388];
function cores(X,types,starts,B=79){
 const prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;};
 const A=types.flatMap((j,i)=>X[j].map(x=>starts[i]+x)), H=types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(k=>!X[j].includes(k)).map(k=>[i+1,k,starts[i]+k]));
 const safe=p=>{const bad=new Set(A.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(r=>!bad.has(r));};
 const P=Array.from({length:B-1},(_,i)=>i+2).filter(prime), R=P.map(safe);
 const U=H.filter(([, ,x])=>P.every((p,i)=>R[i].length!==1||x%p!==R[i][0]));
 if(U.length>=31)throw Error("width");
 const pop=m=>m.toString(2).replace(/0/g,"").length, w=new Map();
 for(let p=2;p<=A.length+U.length;p++)if(prime(p)){
  const G=safe(p).map(r=>U.flatMap((v,i)=>v[2]%p===r?[1<<i]:[]));
  if(!G.length)throw Error("not wheel admissible");
  if(G.some(g=>g.length===0))continue;
  let C=[0];for(const g of G)C=C.flatMap(x=>g.map(y=>x|y));
  for(const m of C){if(!w.has(m))w.set(m,[]);w.get(m).push(p);}
 }
 const minimal=[];
 for(const m of [...w.keys()].sort((a,b)=>pop(a)-pop(b)||a-b))if(!minimal.some(x=>(x&m)===x))minimal.push(m);
 return {N:U.length,M:minimal.map(m=>({holes:U.filter((_,i)=>m>>i&1),primes:w.get(m)}))};
}
function indep(q){
 const marks=[...new Set(q.M.flatMap(z=>z.holes.map(h=>h[2])))];
 const E=q.M.map(m=>m.holes.reduce((a,h)=>a|1<<marks.indexOf(h[2]),0));
 if(marks.length>22)throw Error("too many interacting");
 const C=Array(marks.length+1).fill(0);for(let m=0;m<1<<marks.length;m++)if(E.every(w=>(m&w)!==w))C[m.toString(2).replace(/0/g,"").length]++;
 while(C.at(-1)===0)C.pop();
 let P=C;for(let i=marks.length;i<q.N;i++)P=P.concat(0).map((v,j)=>v+(P[j-1]??0));return {core:C,free:q.N-marks.length,P,max:P.length-1,top:P.at(-1),total:P.reduce((a,b)=>a+b,0)};
}
function rough(X,types,starts,B){
 const prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;};
 const A=types.flatMap((j,i)=>X[j].map(x=>starts[i]+x)), H=types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(k=>!X[j].includes(k)).map(k=>starts[i]+k));
 const P=Array.from({length:B-1},(_,i)=>i+2).filter(prime), Rs=P.map(p=>{const r=new Set(A.map(x=>x%p));return Array.from({length:p},(_,v)=>v).filter(v=>!r.has(v));});
 const U=H.filter(x=>P.every((p,i)=>Rs[i].length!==1||x%p!==Rs[i][0]));
 const pop=m=>m.toString(2).replace(/0/g,"").length;
 let C=new Map([[0n,1n]]);for(let i=0;i<P.length;i++){const r=Rs[i].map(v=>U.reduce((m,x,j)=>m|(x%P[i]===v?1n<<BigInt(j):0n),0n));const D=new Map();for(const [m,w] of C)for(const y of r)D.set(m|y,(D.get(m|y)??0n)+w);C=D;}
 const n=Math.min(...[...C.keys()].map(pop));const best={};for(const [m,w] of C){let k=U.length-pop(m);best[k]=(best[k]??0n)+w;}
 return {U:U.length,dim:U.length-n,best:Object.fromEntries(Object.entries(best).map(([k,v])=>[k,String(v)]))};
}
const results=[];
for(const t of [[0,0,0,0,2],[0,0,0,1,2]]){
 const c=cores(X,t,starts),i=indep(c),r=rough(X,t,starts,79);
 if(i.free!==13||i.core.join()!=="1,6,13,11,3"||c.N!==19)throw Error("complex");
 results.push([c.M,r.best]);
}
if(JSON.stringify(results[0][0])!==JSON.stringify(results[1][0]))throw Error("different labeled cores");
if(JSON.stringify(results[0][1])!=='{"13":"6","14":"5","15":"5","16":"5","17":"3"}'||
 JSON.stringify(results[1][1])!=='{"14":"1","15":"3","16":"5","17":"3"}')throw Error("phase law");
```
