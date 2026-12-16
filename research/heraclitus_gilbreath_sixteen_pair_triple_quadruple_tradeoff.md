# Trading forbidden triples for minimal quadruples in the sixteen-pair wheel

In Hardy's [sharp partial-transversal count](https://github.com/eliottcassidy2000/math/blob/4d5ff8b90e89eb71b459b345b8f122687632cfe9/research/gilbreath-sixteen-pair-sharp-partial-transversal-polynomial.md), exactly 58 extra triples are necessary and one optimal bank has 42 extra minimal quadruples. Here T counts failed three-element selections that choose at most one endpoint per pair. Q counts inclusion-minimal failed four-element selections with that same restriction. In the same original two-block, width-eight, full-mask, no-background model with exactly 16 disjoint pair conflicts and no other pair conflicts,
```
             Q + 3(T−58) ≥ 42 .
```
Equality is attainable at **(T,Q)=(58,42),(59,39),(60,36)**. Thus among banks with the fewest extra triples, 42 quadruples are forced. Minimizing one obstruction size can go against minimizing the next. This does not determine the smallest Q with no restriction on T.

## Partition the pairs, then count which quadruples a new triple can remove

Assign each pair to a prime where it fails. By the [pair capacities and CRT assembly](https://github.com/eliottcassidy2000/math/blob/4efb344724b70d834ae172d3786a0775b7ddd756/research/gilbreath-matching-transversal-exact-survival-plateau.md), the counts at 16 saturate to (1,2,7,4,2) at primes (11,13,17,19,23). The groups are disjoint. Any locally failed triple in a group is therefore a distinct globally failed triple; no other group accounts for that set. A local minimal quadruple disappears from the *global minimal* count only if it contains a globally failed triple which is locally admissible in its own group. Pairs and singleton selections at the global level are admissible inside any such quadruple, by the hypothesis on the pair graph. Each extra triple is in at most one of the disjoint groups if it can hide a local quadruple at all.

The exact local census below records (prime, normalized prefix ratio, number of banks, locally failed triples, local minimal quadruples, maximum local minimal quadruples containing one locally admissible triple).
```
17 8 1 52 45 4
17 12 1 49 41 3
19 5 8 12 0 0
19 5 4 9 1 1
```
Groups of size at most two contribute neither triples nor quadruples. Put s=T−58≥0. When both better triple profiles occur, there are at least 42 local minimal quadruples and each of the at most s additional global triples hides at most three. When only the prime-19 profile is worse, there are 41 local quads, at least 61 local triples and hiding capacity at most three per additional triple, giving Q≥50−3s. When the prime-17 profile is worse, there are at least 45 local quads and at least 61 local triples, and one extra triple hides at most four. Thus Q≥57−4s, which implies the assertion for s≤13. At s≥14 it follows from Q≥0.

## Sharp at the first three budgets

Use the simultaneous local maxima from the source. Index the endpoints at the prime-17 bank starting at zero, listing the pairs in this order:
```
(0,10), (2,8), (3,7), (4,6), (11,16), (12,15), (13,14)
```
These are letters, with prefix ratio 12. In **endpoint indices** the two locally admissible triples (8,10,12) and (4,9,13) each lie inside exactly three of its 41 local minimal quadruples, and the two sets of containing quadruples are disjoint.

For T=59, add just the first as a forbidden triple at spare prime 29, ratio 0 and active letters (1,10,14). For T=60 add the second at prime 31, ratio 3 and active letters (4,5,21). At each added wheel, all other labels use the silent step 0; every proper subset of the three active labels leaves at least one hole. These witnesses do not add a pair conflict. CRT over the designated primes chooses the prefix ratio and every letter at all of them simultaneously, with C≡K≠0 and letters ≡2 mod 3. Choose positive even C,K with K>C/3 by increasing K in its CRT class, and choose each letter large enough for its strict first hit. Collapse all other relevant wheels except 3 by a common scaling, exactly as in the source. Thus the globally added minimal nonfaces are exactly the specified triples, and each removes its three local quadruples without adding any new minimal quadruple.

## Integer replay

This uses no physical-height search. Every relevant local letter residue is attainable by the marked CRT construction. Build each bank in the two small wheels, tally minimal quadruples, and count each admissible triple's containment degree.
```js
function wheel(p,c) {
 const mod=x=>(x%p+p)%p,U=(1n<<BigInt(p))-1n,bit=x=>1n<<BigInt(mod(x));
 let z=0,H=1n;for(let j=0;j<16;j++){z=mod(z+c+(j<8?(j%2===0?1:0):5));H|=bit(z);}
 return [U^H,Array.from({length:p},(_,t)=>{let v=H;for(let j=1;j<=8;j++)v|=bit(z+j*(c+t));return U^v;})];
}
function census(p,k) {
 const out=new Map;
 for(let c=0;c<p;c++){
  const [H,B]=wheel(p,c);if(!H)continue;
  const dis=(a,b)=>!(B[a]&B[b]);const E=[];
  for(let a=0;a<p;a++)if(B[a])for(let b=a+1;b<p;b++)if(B[b]&&dis(a,b))E.push([a,b]);
  const compat=(e,f)=>e.every(a=>f.every(b=>a!==b&&!dis(a,b)));
  function bank(S,A){
   if(S.length<k){for(let j=0;j<=A.length-(k-S.length);j++)bank([...S,A[j]],A.slice(j+1).filter(e=>compat(e,A[j])));return;}
   const W=S.flat().map(t=>B[t]),live=[],q=[];let n=0;
   function take(j,m,L){
    if(j===k||L.length===4){
     if(L.length===3){if(m)live.push(L);else n++;}
     if(L.length===4&&!m&&L.every((_,i)=>L.reduce((v,x,a)=>i===a?v:v&W[x],H)))q.push(L);
     return;
    }
    take(j+1,m,L);
    for(let b=0;b<2;b++)take(j+1,m&W[2*j+b],[...L,2*j+b]);
   }
   take(0,H,[]);
   const shadows=live.map(t=>[t,q.map((b,i)=>t.every(a=>b.includes(a))?i:-1).filter(i=>i>=0)]);
   const mx=Math.max(0,...shadows.map(a=>a[1].length));
   const key=[p,c,n,q.length,mx].join();out.set(key,(out.get(key)||0)+1);
   if(p===17&&c===12){
    const A=shadows.find(([t])=>String(t)==='8,10,12')[1],B=shadows.find(([t])=>String(t)==='4,9,13')[1];
    if(A.length!==3||B.length!==3||A.some(i=>B.includes(i)))throw Error('shadow overlap');
   }
  }
  bank([],E);
 }
 return [...out].sort();
}
const check=[[17,7],[19,4]].map(a=>census(...a));
if(JSON.stringify(check)!=='[[["17,12,49,41,3",1],["17,8,52,45,4",1]],[["19,5,12,0,0",8],["19,5,9,1,1",4]]]')throw Error(JSON.stringify(check));
for(const [p,c,...ts] of [[29,0,1,10,14],[31,3,4,5,21]]){
 const [H,B]=wheel(p,c);const vs=ts.map(t=>B[t]);
 if(!H||(vs[0]&vs[1]&vs[2])||vs.some((v,i)=>!(v&vs[(i+1)%3])))throw Error(p);
}
```

Only finite synthetic wheel admissibility is proved.
