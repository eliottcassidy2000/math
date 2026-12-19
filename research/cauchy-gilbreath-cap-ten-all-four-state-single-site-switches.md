# Every cap-ten hot single-site switch beyond 33 gaps has four admissible states

The two 46-gap frontier words were first related by [Nemenyi's silent edit](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md). [Parmenides's four-state result](https://github.com/eliottcassidy2000/abstract-structures/blob/b21a2bf0fdbba721d6c54aecd18e10d21688ddd2/concepts/local-update-global-read/gilbreath-silent-vertex-four-states-exact-adjacency-price.md) found all four occupancy choices with an optimal adjacency fence for that case. This expands the test from the two longest words to all 924 oriented admissible hot words of more than 33 gaps from the [extinction census](./cauchy-gilbreath-cap-ten-complete-extinction-strata.md). All claims below are exact finite counts or consequences of CRT, not prime witnesses.

## Result

Normalize the left endpoint to zero. A switch is an unordered pair of distinct hot words of the same length and span whose prime-offset sets differ by one interior offset on each side. The common part, retaining both endpoints, is the core. This gives exactly **1,154 oriented switches** (reflection is not quotiented). Every switch moves one site by four, across no other site. Every switch has all four states admissible: neither site, one site only, the other only, both. And the hot indicator of the terminal integer apex is **exactly XOR** of the two occupancy bits across all 1,154 switches:

- Each of the one-site states has apex 2 by the construction of the census.
- Neither-site and both-site apices, respectively, are (0,0) in 710 cases, (0,1) in 210, (1,0) in 184, and (1,1) in 50.

The distinction here is exact equality of *integer rows* for the one-site states, not only their parity. In 108 switches the rows first coincide at depth 3. The other merge depths, with counts, are 1:14; 5:6; 7:348; 8:4; 9:52; 10:52; 11:354; 13:204; 33:4; 34:2; 36:6. The maximum merge depth is 36 on 37-gap words, so the first agreeing row is then just the apex. For example the two half-gap words

    2345454354531234515154515154321545454
    2345454354351234515154515154321545454

are strings of single-digit half-gaps and replace offset 88 with 84; their both-site and neither-site apices are 0. There are only two switches with 46 gaps, the original pair and its reverse; their occupancy-ordered apices (neither, first only, second only, both) are (1,2,2,0).

Every four-state joint admissibility check above implies the existence of a compositeness fence for each chosen state, without claiming the optimized cost for all switches. For a mode, give every excluded interior offset a distinct prime larger than the enclosing span and force it to be zero mod that prime. No designated endpoint shares its residue at that prime. CRT then combines these congruences. At primes dividing the progression modulus no endpoint form is identically zero; at all other primes the offsets still omit a class by the admissibility check. Dickson would be enough to realize each resulting set of endpoint forms. Insertion or removal changes the number of gaps, and the neither-site state need not stay under cap ten; all four apices were computed without assuming a common width or that cap for the neither-site state.

## Replay on the complete extinction catalog

In the linked census, emit each word at the point it first passes the "extra" wheel, just before tallying. Its `seen` filter already deduplicates by oriented word at each extinction depth; the first-extinction condition makes different strata disjoint. Put the resulting strings in `words`. The code below needs no offset data from elsewhere.

```js
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:67},(_,i)=>i+1).filter(prime);
const passes=X=>P.every(p=>p>X.length||new Set(X.map(x=>x%p)).size<p);
function rows(X){
  let a=X.slice(1).map((v,i)=>(v-X[i])/2), out=[a];
  while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}
  return out;
}
const groups=new Map();
for(const word of words){
  const X=[0];for(const c of word)X.push(X.at(-1)+2*Number(c));
  const R=rows(X);
  for(let j=1;j+1<X.length;j++){
    const core=X.slice(0,j).concat(X.slice(j+1)), key=core.join(",");
    if(!groups.has(key))groups.set(key,{core,views:[]});
    groups.get(key).views.push([X[j],R]);
  }
}
let total=0;const merge={}, cold={};
for(const {core,views} of groups.values())for(let i=0;i<views.length;i++)
for(let j=i+1;j<views.length;j++){
  const [x,A]=views[i],[y,B]=views[j],both=[...core,x,y].sort((a,b)=>a-b);
  if(Math.abs(x-y)!==4||core.some(z=>Math.min(x,y)<z&&z<Math.max(x,y)))throw Error("shift");
  if(!passes(core)||!passes(both))throw Error("wheel");
  const a=rows(core).at(-1)[0],b=rows(both).at(-1)[0];
  if(a>1||b>1||A.at(-1)[0]!==2||B.at(-1)[0]!==2)throw Error("XOR");
  const d=A.findIndex((row,t)=>row.every((v,k)=>v===B[t][k]));
  merge[d]=(merge[d]??0)+1;cold[[a,b]]=(cold[[a,b]]??0)+1;total++;
}
console.log(total,merge,cold);
```

Coverage through prime 67 is more than enough: both-site cases have at most 48 selected offsets; any larger prime is automatically omitted. The finite counting proof groups by an erased physical site, as suggested by the [local-update/global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md). Three older methodological checks: [November square-sum recovery](../05-knowledge/results/square_sum_archive_stability_20261102/RECOVERY.md) warns against confusing a repeated transcript with a distinct case; [October adaptive mod-19 memory](../05-knowledge/results/adaptive_mod19_certificate_memory_20261004.md) keeps the named source as a sidecar; [July unit-residue lemma](../01-canon/theorems/THM-593-unit-residue-lemma-tight-slope.md) illustrates why complete forbidden-residue checks cannot be replaced by average density. None supplies a theorem about the occurrence of these prime tuples.
