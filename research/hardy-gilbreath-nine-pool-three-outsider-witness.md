# The nine-pool obstruction has a witness on at most three outsiders

This independently compresses [Shannon's sharp ten-read result](https://github.com/eliottcassidy2000/math/blob/9a4f65bc8785e48e831f0c6465bd7125816bdcf6/research/shannon-gilbreath-pascal-two-lies-full-eight-spares-penultimate-gate.md) for two silent lies and distinct adaptive pools, on the four-mark finite Pascal diagnostic. No decision tree over eight outsiders is needed. After [the Fano opening classification](https://github.com/eliottcassidy2000/abstract-structures/blob/7adffb9bdd803c53987ff49b80cd4f2e180fa5e2/abstract-concepts/gilbreath-pascal-hamming-outsider-fano-star.md) and [Weil's terminal-point rule](https://github.com/eliottcassidy2000/math/blob/19430c7076d3f902dc089bd93b4dad265f88abef/research/weil-gilbreath-two-lies-hamming-terminal-fano-point.md), checking at most three outsider coordinates already rules out every nine-query policy. This compression concerns the obstruction, not a claim that all adaptive questions can be interpreted in the three-outsider model.

## Three-coordinate witness reduction

Write the state difference as (x,u), where x lists deleted named toggles and u lists active outside toggles. It is bad iff wt(x)>wt(u). There is an injective lift of any restriction: use the chosen outsiders, and set all other outsiders to zero.

Along the first six queries of the honest Hamming opening report zero five times, then one at position a. Let S and T be the bad states whose truthful six-bit words have distances one and two from this report. There is no distance-zero rival: on the honest path all seven report coordinates have distance at least three from every bad tape. Write q for the next query after the disagreement (it need not equal the honest seventh query). Necessarily q=1 on all of S. Otherwise, on its report-zero branch, a bad tape and the reference would each have one lie left, which cannot be resolved in two questions: report the reference's truth on the first and the bad tape's truth on the second.

After the seventh report is zero, all survivors are at grade two, and their set is S union {w in T: q(w)=0}. For two remaining fresh queries to separate them from a reference that can still lie once, both evaluations have to be 1 on this set. More explicitly, the first must be 1 for every surviving rival, since a rival agreeing on the first would be indistinguishable on the last. The second, on the branch where the first reports 1, must also be 1 for all rivals. Call these two pools v and w. The already-used sixth pool a is itself 1 on the entire set: a punctured truthful word has weight at least two, and distance at most two from the observed unit report forces its a bit to be 1.

Now retain all four marked coordinates. Retain at most **two outsiders** to keep the three distinct vectors a,v,w distinct when projected. This is always possible: if the marks don't separate the three, a single binary coordinate splits some tied group; at most one further split is needed. Retain **one more outsider** if needed to keep q distinct from the six used pools. Their marked restrictions are distinct nonzero rows of a Hamming bank, so only one used pool can have the same marked restriction as q. The three-coordinate projection still has q=1 on its grade-one states, and the two distinct proposed separators, both different from a, would pass on its report-zero branch. This follows by lifting each projected rival with omitted outsiders zero. For the small search we may even let the two separators repeat any other used pool, or q: only repetition of a itself is forbidden. None exist.

## Exact small replay

The six representatives below are found by applying all invertible marked changes of basis to one Hamming bank, then quotienting by the 24 permutations of the four named toggles. We allow every outsider multiset from the legal alphabet, even when Weil's additional terminal availability condition fails. The first five ordered rows do not matter: their reports all agree and only their identity as used pools is relevant.

```js
const wt=x=>x?1+wt(x&(x-1)):0, par=x=>wt(x)&1;
const base=[1,2,4,8,7,11,13];let banks=new Map();
for(let m=0;m<65536;m++){
 const a=[m&15,m>>4&15,m>>8&15,m>>12&15], f=x=>a.reduce((v,z,i)=>v^(x>>i&1?z:0),0);
 let S=new Set(Array.from({length:16},(_,x)=>f(x)));if(S.size!==16)continue;
 let C=base.map(f).sort((a,b)=>a-b);banks.set(C.join(),C);
}
const H=[0,1,2,4,8],msg=Array.from({length:16},(_,i)=>i),infos=[];
for(let rows of banks.values()){
 let enc=x=>rows.reduce((m,q,i)=>m|(par(q&x)<<i),0),C=msg.map(enc);
 let alph=Array.from({length:128},(_,i)=>i).filter(a=>msg.every(x=>wt(x)<2||wt(C[x]^a)>=3));
 if(alph.length!==6)continue;let E=alph.find(x=>!C.includes(x)),j=C.findIndex(x=>wt(E^x)===1),star=E^C[j];
 infos.push({rows,C,alph,star,j});
}
function perm(x,a){return a.reduce((v,i,j)=>v|((x>>i&1)<<j),0)}
const perms=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)if(new Set([a,b,c,d]).size===4)perms.push([a,b,c,d]);
let reps=[];for(let a of infos)if(!reps.some(x=>perms.some(p=>a.rows.join()===x.rows.map(y=>perm(y,p)).sort((a,b)=>a-b).join())))reps.push(a);

const count=[];
for(let h=0;h<=3;h++){
 const Q=Array.from({length:(1<<(4+h))-1},(_,i)=>i+1);
 const bad=Q.filter(x=>wt(x&15)>wt(x>>4));
 let examined=0;
 for(const {rows,C,alph,j:s} of reps){
  const exc=alph.find(a=>!C.includes(a));
  const j=Math.log2(exc^C[s]),off=127^(1<<j);
  function visit(types,lo){
   if(types.length<h){
    for(let i=lo;i<alph.length;i++)visit([...types,alph[i]],i);
    return;
   }
   const enc=x=>C[x&15]^types.reduce((y,c,i)=>y^((x>>(4+i)&1)?c:0),0);
   const bank=rows.map((r,i)=>r|types.reduce((y,c,k)=>y|((c>>i&1)<<(4+k)),0));
   for(let a=0;a<7;a++)if(a!==j){
    examined++;
    const U=new Set(bank.filter((_,i)=>i!==j)),S=[],T=[];
    for(const x of bad){
     const d=wt((enc(x)&off)^(1<<a));
     if(d===1)S.push(x);
     if(d===2)T.push(x);
    }
    for(const q of Q)if(!U.has(q)&&S.every(x=>par(q&x))){
     const live=[...S,...T.filter(x=>!par(q&x))];
     let n=0;
     for(const v of Q)if(v!==bank[a]&&live.every(x=>par(v&x)))if(++n===2)
      throw Error("found two eligible separators");
    }
   }
  }
  visit([],0);
 }
 count.push(examined);
}
if(banks.size!==120||infos.length!==40||reps.length!==6||count.join()!=="36,216,756,2016")throw Error("enumeration count");
```

Thus 3,024 small marked-bank / multiset / penultimate-site combinations suffice, independent of the total available outsider count. The sharp ten-pool upper bound can ignore all outsiders, as in the [four-toggle quotient policy](https://github.com/eliottcassidy2000/math/blob/f2d520be7ac2639d11bcdf6a184148b61b6d3487/research/cauchy-gilbreath-pascal-distinct-quotient-mixed-faults.md). The finite certificate makes no statement about contiguous intervals, prime adjacency or Gilbreath at unbounded depth.
