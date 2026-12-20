# The cap-eleven equality tape can admit at most 107 extra primes

Take the 141 marked offsets of the [cap-eleven equality tape](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js), of span 1826. The current finite height exclusion says that no all-marked prime translation has been found in the searched range. Separately, if all its marked sites are prime at a start above 113, then **at most 107 unmarked addresses in the span can also be prime**. The 107-extra cap is sharp for prime-tuple admissibility, including on the reflected tape. Under Dickson's conjecture it is sharp for the actual pattern of interruptions, and zero interruptions is also conditionally possible. This is not an unconditional existence statement at any height.

Of 1,686 unmarked interior addresses, exactly 1,564 are already forced composite by the singleton residue layers through 47. Their residual 122 addresses can each separately be added as a prime mark. Jointly, however, the wheel forces at least 15 more to be deleted. The 11 relevant wheel primes are 53,59,61,67,71,73,79,83,89,97,113. Other primes with multiple allowed start residues have an allowed residue avoiding all 122 residual marks and so impose no new charge. Primes beyond 263 need no testing: the union of the original marks and all 122 residual addresses has only 263 points.

## Exact union minimization

At each wheel prime p, the selected marks allow a set of starting residues A_p. Choosing r in A_p forces a specific subset of the residual marks to be removed, those u with u+r≡0 mod p. Minimize the *union* of these removed sets, not the sum of their sizes. The minimizing union in this replay is
```
252 272 326 480 548 570 606 866 908 936 1172 1290 1332 1550 1748
```
Among the 11 relevant primes the chosen residues are indexed by 61:0, 59:2, 53:3, 67:2, 71:3, 73:2, 83:1, 89:1, 79:5, 97:0, 113:10 (zero-based in increasing residue order). Pick any compatible residue avoiding the whole residual set at the other primes. This proves admissibility of the resulting 248-site bank.

For exactness, the following verifier uses the offset array z from the pinned source above. Its pruning bound adds minimum required deletion counts only for primes whose *possible remaining supports* are disjoint. Thus overlap cannot invalidate a prune.
```js
const pr=[];for(let p=2;p<=263;p++)if(!pr.some(d=>d*d<=p&&p%d===0))pr.push(p);
const H=z.at(-1), marks=new Set(z), allowed=new Map();
for(const p of pr){
  const bad=new Set(z.map(x=>(p-x%p)%p));
  const a=Array.from({length:p},(_,i)=>i).filter(i=>!bad.has(i));
  if(!a.length)throw Error("original tape is not admissible");
  allowed.set(p,a);
}
const keep=Array.from({length:H-1},(_,i)=>i+1).filter(x=>!marks.has(x)&&
  pr.every(p=>allowed.get(p).length!==1||(allowed.get(p)[0]+x)%p!==0));
function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const rows=pr.map(p=>allowed.get(p).map(r=>keep.reduce((s,u,i)=>
  (u+r)%p===0?s|(1n<<BigInt(i)):s,0n))).filter(a=>!a.includes(0n))
  .map(a=>a.sort((x,y)=>pop(x)-pop(y))).sort((x,y)=>x.length-y.length);
let best=keep.length+1,visited=0;
function visit(i,b){
  visited++;const cost=pop(b);if(cost>=best)return;
  if(i===rows.length){best=cost;return;}
  const disjoint=[];
  for(let j=i;j<rows.length;j++){
    const D=rows[j].map(x=>x&~b);
    disjoint.push([D.reduce((s,d)=>s|d,0n),Math.min(...D.map(pop))]);
  }
  let lb=0,used=0n;
  for(const [u,m] of disjoint.sort((x,y)=>y[1]-x[1]))
    if(!(u&used)){lb+=m;used|=u;}
  if(cost+lb>=best)return;
  for(const d of rows[i])visit(i+1,b|d);
}
visit(0,0n);
if(keep.length!==122||rows.length!==11||best!==15)throw Error("ledger");
console.log({visited,maximum:keep.length-best});
```

The same CRT argument used for conditional consecutive realizations also realizes the maximum-interruption admissible bank under Dickson: assign each of its unselected sites a distinct helper prime larger than the span, and force a composite at that site on one progression. No retained offset is killed by those helper primes. This argument also works with only the original selected bank, yielding the separate conditional zero-interruption result.
