# The arities of minimal modular insertion obstructions

For two mandatory prime endpoints and \(m\) distinct optional interior prime sites, ask that every proper optional subfamily be admissible, but the full family fill some prime residue clock. [Shannon’s actual witnesses through six](https://github.com/eliottcassidy2000/math/blob/e6e74ea96f7ac11e3d51d4e52889f4704aaaeee6/research/gilbreath-actual-minimal-span-insertion-obstructions-through-six.md) prompted the following complete arity answer and the first higher-span tests.

**Theorem.** Such a modular obstruction exists exactly at the positive arities \(m\) for which \(m+1\) or \(m+2\) is an odd prime. In particular seven and eight optional sites cannot have this minimal modular obstruction at *any* span (this does not rule out an obstruction to actual primes other than a filled residue clock). The next arities are nine and ten. Their least even wheel-obstructed spans are **50 and 66**, respectively, with **4 and 152** minimizing optional banks in the orientation that fixes both endpoints.

For necessity choose a filled prime clock \(p\). Deleting any single optional site must unfill it, so every optional site supplies a distinct residue absent at either endpoint. Thus the endpoints supply one or two additional classes, giving \(p=m+1\) or \(m+2\). At large odd prime starts every offset is even, so \(p=2\) cannot fill. For sufficiency let \(p\) be an eligible odd prime and \(M\) the product of other primes at most \(m+2\). Take offsets spaced by \(M\). If \(p=m+2\), set endpoints 0 and \((p-1)M\), with the \(p-2\) intermediate multiples optional. If \(p=m+1\), set endpoints 0 and \(pM\), with all \(p-1\) intermediate multiples optional. At every small prime other than \(p\) the points share a single residue; at \(p\) deleting an optional site creates a hole. No larger prime can fill from this bank. This construction proves arity feasibility but does not optimize span.

## Least spans after the two missing arities

For nine and ten the only obstruction prime is 11. At a proposed even span \(E\), fix a missing residue at every other prime through \(m+2\), each disjoint from the endpoints, and retain only unblocked even interior offsets. A valid bank is exactly one retained representative from each missing class mod 11 of the two endpoints. This is a small finite Cartesian product: it accounts for all banks even if some were generated with multiple choices of missing residues. The least spans above come from enumerating \(E\) in increasing order by this rule; the output is deduplicated by the named offsets, not by reflection.

Actual-prime scan through \(10^8\), including all nonselected interior sites, gives nine-slot and ten-slot banks with **468 of 511** and **841 of 1023** proper subsets witnessed respectively:

- \(E=50\), bank \(\{8,12,14,18,20,24,32,38,48\}\), last first witness at \(85,902,269\).
- \(E=66\), bank \(\{10,12,16,28,40,42,46,48,52,58\}\), last first witness at \(99,173,731\).

These are finite positive counts, not full actual realization at arities nine or ten. For every wheel-feasible arity, **Dickson** would give every proper subset as an actual consecutive-prime pattern: for each chosen subset, preserve its admissibility and guard the other sites by fresh congruences, as in the [general guard construction](https://github.com/eliottcassidy2000/math/blob/b3e038df1ee002b035afde626529bad6b685cce7/research/gilbreath-generic-rail-consecutive-prime-guard-linear-log-modulus.md). Identifying the allowed visible clause arities is not a SAT reduction, and says nothing about clauses after introducing auxiliary labels.

~~~js

function extrema(m,P){
 const q=[2,3,5,7,11,13,17,19].filter(x=>x!==P&&x<=m+2);
 for(let E=2;E<6000;E+=2){
  const same=E%P===0;if(m!==P-(same?1:2))continue;
  const banks=new Set();
  function f(i,B,C){
   if(i<q.length){const p=q[i];for(let r=0;r<p;r++)if(r&&r!==E%p)f(i+1,B.filter(x=>x%p!==r),C.concat(r));return;}
   const A=Array.from({length:P},()=>[]);
   for(const x of B)if(x%P&&x%P!==E%P)A[x%P].push(x);
   const X=A.filter((a,r)=>r&&r!==E%P);
   if(X.some(x=>!x.length))return;
   const pick=(i,a)=>{if(i===X.length){banks.add(a.sort((x,y)=>x-y).join());return;}for(const x of X[i])pick(i+1,[...a,x]);};
   pick(0,[]);
  }
  f(0,Array.from({length:E/2-1},(_,i)=>2*i+2),[]);
  if(banks.size)return {m,E,count:banks.size,patterns:[...banks].map(a=>a.split(',').map(Number))};
 }
}

function scan(N,rows){
 const A=new Uint8Array((N>>1)+1);A[0]=1;
 for(let p=3;p*p<=N;p+=2)if(!A[p>>1])for(let j=p*p;j<=N;j+=2*p)A[j>>1]=1;
 return rows.map(({m,E,patterns})=>{
  const hist=new Map();
  for(let p=13;p+E<=N;p+=2)if(!A[p>>1]&&!A[(p+E)>>1]){
   let h=0;for(let j=2;j<E;j+=2)if(!A[(p+j)>>1])h+=2**(j/2-1);
   if(!hist.has(h))hist.set(h,p);
  }
  return patterns.map(B=>{
    const full=B.reduce((a,j)=>a+2**(j/2-1),0);let missing=[],last=0;
    for(let h=(full-1)&full;;h=(h-1)&full){const p=hist.get(h);if(!p)missing.push(B.filter(j=>h & (1<<(j/2-1))));else last=Math.max(last,p);if(!h)break;}
    return {m,E,B,missingCount:missing.length,missing:missing.slice(0,5),last};
  }).sort((a,b)=>a.missingCount-b.missingCount||a.last-b.last).slice(0,4);
 });
}

const a=[extrema(9,11),extrema(10,11)];
if(a.map(r=>[r.E,r.count].join(':')).join()!=='50:4,66:152')throw Error('minima');
const b=scan(100000000,a);
if(b.map(v=>v[0].missingCount).join()!=='43,182')throw Error('actual scan');
console.log(b.map(v=>v[0]));
~~~
