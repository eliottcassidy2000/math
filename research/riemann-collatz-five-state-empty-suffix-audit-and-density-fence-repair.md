# Empty suffix audit and repair of the five-state Collatz density census

**Exact finite audit.** This repairs a census filter in [Shannon's five-state two-place Patricia proof](https://github.com/eliottcassidy2000/math/blob/7fbbb42864de9c19806b63a19e5b583061310dad/research/shannon-collatz-five-state-two-place-patricia-density-fence.md). The substantive density fence 29/34 survives; the candidate count increases. The analogous gap at state budgets three and four is completely closed using the existing necessary tests, so the positive-source classification through four remains intact. This is not an attack on the forest theorem itself.

## Issue

The published replay's function minimal starts with output-bit classes and iterates the signature (class(delta0),class(delta1)), dropping the current output class. This distinguishes exact-length suffix tapes, which is useful for asymptotic blocks, but is not Moore DFAO minimization. The empty suffix must remain observable. Full refinement uses (class(i),class(delta0),class(delta1)) at every iteration, so partitions monotonically refine. Stabilization computes equality under all finite suffixes INCLUDING the empty one.

For example D=[[0,1],[0,2],[0,3],[0,4],[0,0]], output mask1 reads whether the trailing-one run is zero modulo five. All five states are distinguishable by all-one suffixes. At any FIXED nonzero suffix length, only the all-one suffix can distinguish initial states, because any zero resets the machine; so the old filter never reaches five classes. The generated word is nonperiodic: at n=2^j-1 the output depends on j mod5, whereas n+p has fixed trailing-one length for each fixed positive period candidate p and large j.

## Corrected exact census

Full minimal nonconstant accessible machines at 3,4,5 states: 218,8920,477092. The old test counts 152,6674,381582. Hence it skipped respectively 66,2246,95510 truly minimal machines.

Replay below uses the exact tests from the [published five-state JS](https://github.com/eliottcassidy2000/math/blob/cf38fe077906517d38826ecc5da18d2c35b4e37d/research/code/shannon-collatz-five-state-two-place-density-fence.js), untouched except selecting the skipped genuinely minimal machines. Periodic machines go to the independently closed periodic half. Counts:

| m | skipped | periodic | negative | initial collision | constant | remain after initial | remain U32 | remain U128 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|3|66|18|30|18|0|0|0|0|
|4|2246|164|1423|569|60|30|0|0|
|5|95510|1720|64418|24419|1795|3158|480|203|

All 30 missing four-state cases close at horizon 32. Every positive forest witness was independently checked by the original verify/Kruskal routine (same exact integer powers).

Of the 203 extra five-state survivors, 34 have density one and 169 do not. The minimum phase density is 24/28=6/7, attained by D=[[0,1],[2,3],[4,1],[4,2],[1,0]], mask23. Only one extra candidate lies below 7/8; it remains after targeted horizons 512 and 2048. Since 6/7>29/34, the published density floor is unaffected. Adding these disjoint candidates to the original 2647 gives **2850**, of which **1895** have density one and **955** do not. These are merely candidates, not realizable sources. The independently chosen density-one-only fractional test bank is not recalculated here.

## Standalone patch to the published replay

Load the published JS source and retain everything before the line beginning `let hist={},survives=[]`. Then append the following. It uses the original functions and original verifier, with a separate exact minimizer.

```js
function trulyMinimal(D,mask){
 let cl=D.map((_,i)=>mask>>i&1);
 for(let k=0;k<D.length;k++){
  let mp=new Map;
  cl=D.map((r,i)=>{
   let key=[cl[i],cl[r[0]],cl[r[1]]].join(',');
   if(!mp.has(key))mp.set(key,mp.size);
   return mp.get(key)
  });
  if(mp.size===D.length)return true
 }
 return false
}
for(let m of [3,4,5]){
 let omitted=0,periodic=0,negative=0,other={},r=[];
 transitions(m,D=>{
  let s=stateTape(D,65),per=null;
  for(let mask=1;mask<(1<<m)-1;mask++){
   if(minimal(D,mask)||!trulyMinimal(D,mask))continue;
   omitted++;if(!per)per=periodsByD(D);
   if(per[mask]<Infinity){periodic++;continue}
   let v=lim(D,mask),bad=false;
   for(let p of v){let g=0;for(let u=1;u<=32;u++){
     g+=p.num[s[u-1]];
     if(g*Math.log2(3)<p.den*u-1e-8&&!exactSign(g,p.den*u)){
      negative++;bad=true;break
     }
    }if(bad)break
   }
   if(bad)continue;
   let w=test(D,mask,32);
   if(w)other[w.kind]=(other[w.kind]||0)+1;
   else r.push({D,mask})
  }
 });
 console.log({m,omitted,periodic,negative,other,left:r.length});
 for(let U of [32,128,512,2048]){
  let n=[],k=0;
  for(let c of r){
   if(U>128&&!lim(c.D,c.mask).some(p=>8*p.num[0]<7*p.den)){n.push(c);continue}
   let w=jointTest(c.D,c.mask,U);
   if(w){verify(c,{...w,U});k++}else n.push(c)
  }
  r=n;console.log({U,k,left:r.length})
 }
 let den1=0,non1=0,min={a:1,b:1};
 for(let c of r){
  let p=lim(c.D,c.mask);
  if(p.every(x=>x.num[0]===x.den))den1++;else non1++;
  for(let x of p){let a=x.num[0],b=x.den;
   if(a*min.b<min.a*b)min={a,b,c}}
 }
 console.log({den1,non1,min})
}
```

## Three archive reminders

* [Session 26 one-apex continuation complexity](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/session26_random_bridges_20261022/session26-tournament/PROOF.md) explicitly reads three suffixes empty,0,10: forgetting the first leaves the H coordinate unprotected. Same continuation-equivalence issue here.
* [Session 103 last forbidden pair guard](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/session103_words_necklaces_20261029/singularity/LAST_FORBIDDEN_SUFFIX_GUARD.md) requires separate empty-suffix and first nonempty-suffix cases; the protected sink is not a generic tail statistic.
* [Cubic FCC/converse quotient](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/cubic-parity-fcc-tournament-converse-four-state-quotient.md) has the same four-state parity shadow for several genuine structural shells, needing actual outdegree magnitude to distinguish transitive and strong. A future-only read is likewise a valid quotient for one question but not an unrestricted output observer.
