# Two individually permissive primes veto every full cap-291 hub return together

In the [five-block hub return compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), prime 29 alone permits 12 return words, and 43 alone also permits returns. Yet **adding just 29 and 43 together** to the base wheel through 13 excludes every complete 180-gap hub return, regardless of the starting residue. It is enough to read the **first** of the five choice blocks, after finding the viable start phases individually. This is not a claim about the unrestricted partial words or an actual prime run.

For each prime p and fixed hub start r mod p, let the mask of a block have one bit per physical alternative, in the published order. A bit is set exactly when all endpoints of that alternative avoid 0 mod p at the chosen start. Discard an r if any block mask is empty, including deterministic blocks. The following are all remaining rows, showing only the five nondeterministic masks encoded as ordinary binary-mask integers:
```
 prime   r     masks
  29    11     4 6 3 1 7
  43    29     1 7 3 3 7
  43    42     3 7 3 3 7
```
CRT certainly aligns the start residues: either 43 phase can be paired with the 29 phase. But it does not align the choice of the first physical block. The only option for 29 there is index 2 (mask 4); for 43 the available options have indices in {0,1} (mask 1 or 3). Thus the joint first mask is empty. Conversely nonempty intersections at every block would suffice because choice blocks have fixed advance and join independently. Here independence of CRT phase labels and compatibility of physical witnesses are distinct statements.

For a finite cross-check, among primes 29–103 that individually admit a return in the base wheel, **(29,43) is the only pair with this incompatibility**. This is a finite search claim, not a uniqueness theorem over all primes. The earlier prime 17 by itself already forbids a full return; the point of the new pair is not a stronger wheel cutoff, but a counterexample to testing primes independently even when no single test rejects all routes.

## Replay

Regenerate `blocks` using the linked five-block proof (through its factor assertion). Then:
```js
const primes=[];for(let p=2;p<=103;p++)if(primes.every(q=>p%q))primes.push(p);
function rows(p){
 const out=[];
 for(let r=0;r<p;r++){
  const m=blocks.map(B=>B.reduce((t,O,i)=>t|(O.every(o=>(r+o)%p)?1<<i:0),0));
  if(m.every(Boolean))out.push([r,m]);
 }
 return out;
}
const A=primes.filter(p=>p>=29).map(p=>[p,rows(p)]).filter(([,R])=>R.length);
const failed=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 if(!A[i][1].some(([,u])=>A[j][1].some(([,v])=>u.every((a,k)=>a&v[k]))))
   failed.push([A[i][0],A[j][0]]);
}
if(JSON.stringify(failed)!=='[[29,43]]')throw Error('paired guard list');
const cut=R=>R.map(([r,m])=>[r,m.filter((_,k)=>blocks[k].length>1)]);
if(JSON.stringify(cut(rows(29)))!=='[[11,[4,6,3,1,7]]]' ||
   JSON.stringify(cut(rows(43)))!=='[[29,[1,7,3,3,7]],[42,[3,7,3,3,7]]]')throw Error('marked phases');
```

This is the same information distinction as [same-word CRT masks](https://github.com/eliottcassidy2000/math/blob/7b2e752ed9332b4743f9563c1d43f1f3661cb357/research/gilbreath-cap291-eight-prime-cutoff104.md), but reduced to a single three-choice marked seam. It does not address the prime-2 boundary.
