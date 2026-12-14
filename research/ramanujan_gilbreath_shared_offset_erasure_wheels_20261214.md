# Shared erasures in a bounded Gilbreath prime wheel

A wheel scans the partial sums of the raw digits g+1 (half the physical offsets) for complete coverage modulo odd primes. A complete test vetoes the given bad cone. Here we erase **offset observations only**. The original gap word and its literal absolute-difference apex remain fixed. Erasing a prime from the sequence and recomputing the gaps is a different operation.

## The residue-fiber formula

For each fully covered prime p, write F(p,r) for the set of offset slots in residue r. The minimum number of slots that must be erased to remove every veto in a bank B is
`min_{(r_p)} |union_p F(p,r_p)|`, with p ranging over initially complete tests.

An incomplete prime never becomes complete by erasing slots. For a complete prime one must erase an entire residue fiber; a choice of one fiber per veto gives a sufficient deletion set and is contained in any deletion set by choosing residues that disappeared. Equivalently, each offset is a hyperedge joining its residue vertices; the objective is the number of hyperedges incident to one selected vertex in each exhausted prime's part.

For one erasure let S_p be the slots that are singleton fibers. All vetoes disappear exactly when the erased slot lies in the intersection of the S_p over initially complete tests; an empty S_p already protects the veto. For a bank chosen uniformly over a family of cones, the exact requirements are to hit, for each word and each erased slot i, the set of initially complete primes whose S_p does not contain i. This is not independent erasure at each prime.

## Literal sharp costs on the published witnesses

The [four-hot exchange and sparse quota report](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) gives a depth-36 witness with full wheel signature {17,23}. The zero-based singleton slots are {8,11,20,23,24} at 17 and {4,6,15,19,22,26,30,31,35} at 23. They are disjoint, so the word costs exactly two shared erasures (for example slots 8 and 4) but just one if either test is used alone. Each of its five sole-exhaustion companion words costs respectively 11, 6, 4, 2, 2 erasures for primes 3, 5, 7, 11, 13. Thus **all seven primes are mandatory at depth 36 if any bank tolerates even one erasure**. A subsequent sufficiency claim must check all bad words, not only these six.

The [height-nine shortened wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21) drops 17 and 19 when no observation is lost. Its depth-38 sole-23 witness, already of height 8 and with just two hot gaps, has singleton slot 1 at 23. Erase this one slot and *no prime whatsoever* vetoes, regardless of bank. This already delays the robust cutoff beyond 38. This is a finite residue model, not a claim about prime realization, actual gaps, or the prime-3 apex.

The archive's [sparse Pascal audit](https://github.com/eliottcassidy2000/math/blob/abb879e4ad524547f97b9e569f167ac2573524dd/research/ramanujan_gilbreath_sparse_pascal_audit_downsets_20261214.md) loses individual output rows; here a physical offset affects every prime chart simultaneously. The distinction explains why redundancy across prime charts can repair an erasure even when neither chart has its own redundant read. Compare [Chase–Hunter–Tao, §§1.4 and 5](https://arxiv.org/html/2607.08712v1) for the deterministic obstruction analysis of the actual absolute-difference problem. The finite predicates here constrain a different piece of that problem.

## Two full-wheel obstructions beyond the unmarked cutoff

Starting from the known no-erasure extremizers and appending or prepending one digit at a time gives the following strict lower bounds. In both cases the apex is exactly 2 and the marked slot (zero-based) is the only occurrence of its residue for the sole exhausted prime. The second obstruction has maximum digit 8, so it applies to both height caps 8 and 9.

| Hot quota | Witness depth | Mark | Sole exhausted prime | Robust cutoff at least |
|---|---:|---:|---:|---:|
| 4 | 37 | 37 | 13 | 38 |
| 2 | 39 | 39 | 3 | 40 |

Both marks are strictly interior. In particular **no bank** can tolerate a single missing offset at the original cutoff in either model, even if all primes are available. These are lower bounds, not robust cutoff computations. Extension along a single live branch and compatibility of a repeated repair are different questions, just as in the [archive's periodic wheel seam](https://github.com/eliottcassidy2000/math/commit/5cc14bc722cff30b5370abb4b09c12f0d94022ce).

## Independent exact replay

```js
const W=[
['2152321232216521231012321021232101613',[17,23],2],
['2200321020223014444030120222323200201',[3],11],
['1202104040104016102212222010221232221',[5],6],
['3401013212234312322125523221231012232',[7],4],
['0123213123131321312321234345012321016',[11],2],
['0123221231250543210123210212310101612',[13],2],
['010132122322212021087012310123222123101',[23],1],
['22321523221231223215232212310105401013',[13],1],
['0101321223222120210870123101232221231210',[3],1]];
for(const [w,P,c] of W){
 let a=[...w].map(Number),s=[0],long=w.length>=39;
 if(![37,38,39,40].includes(w.length)||Math.max(...a)>(long?8:6)||a.filter(d=>d>=4).length>(long?2:4))throw Error('quota');
 for(const d of a)s.push(s.at(-1)+d+1);
 while(a.length>1)a=a.slice(1).map((d,i)=>Math.abs(d-a[i]));
 const Q=[],F=[];
 for(let p=3;p<=s.length;p+=2){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
  const f=Array.from({length:p},()=>[]);s.forEach((z,i)=>f[z%p].push(i));
  if(f.every(b=>b.length)){Q.push(p);F.push(f);}
 }
 function cost(i,z){return i===F.length?z.size:Math.min(...F[i].map(f=>cost(i+1,new Set([...z,...f]))));}
 if(a[0]!==2||String(Q)!==String(P)||cost(0,new Set())!==c)throw Error(w);
 const S=F.map(f=>f.filter(b=>b.length===1).flat().sort((i,j)=>i-j));
 if(P.length===2&&String(S)!=='8,11,20,23,24,4,6,15,19,22,26,30,31,35')throw Error('pair slots');
 const mark={38:37,39:1,40:39}[w.length];
 if(mark!==undefined&&!S[0].includes(mark))throw Error('erased slot');
 console.log({P,c,S});
}
```
