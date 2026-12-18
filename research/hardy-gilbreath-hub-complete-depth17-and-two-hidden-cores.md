# Five omission witnesses classify every 17-return prime bank

The [depth-30 census](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md) found two bad triples at depth 17. They exhaust the obstructions **of every size**: a finite bank of individually 17-permissive primes is inconsistent iff it contains {467,541,677} or {463,593,677}.

This extends the [complete obstruction result at depth seven](https://github.com/eliottcassidy2000/math/blob/90fafb69aac71a98d7c89221f1af970289915692/research/gilbreath-hub-depth7-complete-three-prime-obstruction.md) to a different geometry: a shared center and two pairs. It is still the cap-291 hub wheel, not consecutive-prime realizability.

## Check only maximal banks avoiding the known obstructions

If a bank contains either bad triple it fails. Otherwise its omitted primes meet both triples. The minimal sets doing so are exactly

    {677}, {467,463}, {467,593}, {541,463}, {541,593}.

It suffices to find one physical tuple for each of the five largest banks obtained by deleting those sets from the individually permissive prime bank below the automatic cutoff. The replay finds those tuples by exact intersections of phase boxes, then tests them directly using original integer offsets. Every smaller avoiding bank inherits a witness. Larger primes cannot forbid a tuple because it has at most 180·17+1 endpoints. This is a classification of finite banks; it does not posit one integer start satisfying infinitely many primes.

The same test classifies depths 11, 12, 14 and 26 completely: every incompatible bank contains the unique bad pair reported by the census, namely {331,353}, {283,359}, {397,587}, {709,757}, respectively. Both maximal pair-avoiding banks have witnesses in each case.

But pair uniqueness is not enough at all depths. At depth six the **inclusion-minimal triple {139,193,199}** fails even without 223, despite the unique bad pair being {199,223}. At depth sixteen there is an **inclusion-minimal seven-prime obstruction {347,431,463,547,599,619,677}**, despite the unique bad pair being {571,677}. Delete any one prime from either new core and a surviving tuple exists. I do not claim a complete classification at six or sixteen.

## Replay

Generate `blocks` with the [five-block replay](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), and load the `prepare` and `witness` functions from the depth-30 census linked above. Run the checks below instead of its trailing test loops. A search budget overrun is a failed check, not a disproof. For a returned nonzero box, the verifier chooses a concrete label at every physical position, unions the true offsets, and tests that each retained prime misses at least one starting residue. A prime with a full phase box was already verified to admit every tuple, so it is harmless to omit from the direct test.

```js
function direct(box,m,checked){
 const digs=box.split("").reverse().map(Number),ends=new Set();
 if(digs.length!==5*m||digs.some(v=>!v))throw Error("bad witness");
 for(let r=0;r<m;r++){
  let t=5*r;
  for(const a of blocks){
   const c=a.length===1?0:[0,1,2].find(i=>digs[t]&(1<<i));
   if(a.length>1)t++;
   for(const x of a[c])ends.add(x+60060*r);
  }
 }
 for(const [p] of checked)
  if(new Set([...ends].map(o=>o%p)).size===p)throw Error("offset witness failed "+p);
}
function tested(m,core,omit){
 const sys=prepare(blocks,m);
 const keep=core?sys.banks.filter(([p])=>core.includes(p)):sys.banks.filter(([p])=>!omit.includes(p));
 if(core&&core.length!==keep.length)throw Error("core member");
 const [w]=witness({...sys,banks:keep},200000);
 if(w==="cap")throw Error("branch budget");
 if(w!=="0")direct(w,m,keep);
 return w!=="0";
}
const failed=[[11,[331,353]],[12,[283,359]],[14,[397,587]],[26,[709,757]]];
for(const [m,S] of failed){
 if(tested(m,S)||S.some(p=>!tested(m,null,[p])))throw Error("pair "+m);
}
const triples=[[467,541,677],[463,593,677]];
if(triples.some(S=>tested(17,S)))throw Error("triple");
for(const S of [[677],[467,463],[467,593],[541,463],[541,593]])
 if(!tested(17,null,S))throw Error("transversal");
for(const [m,C] of [[6,[139,193,199]],[16,[347,431,463,547,599,619,677]]]){
 if(tested(m,C)||C.some(p=>!tested(m,C.filter(q=>q!==p))))throw Error("nonminimal");
}
console.log("All maximal-avoidance and minimal-core certificates passed.");
```
