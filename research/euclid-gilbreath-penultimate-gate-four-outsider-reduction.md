# Four outsiders suffice to disprove nine distinct pools for any outsider count

[Shannon's independent full-eight replay](https://github.com/eliottcassidy2000/math/blob/9a4f65bc8785e48e831f0c6465bd7125816bdcf6/research/shannon-gilbreath-pascal-two-lies-full-eight-spares-penultimate-gate.md) finds ten distinct adaptive XOR probes sharp under two silent lies. Here the impossibility extends to **any finite number of outside toggles**, still with four marked ones and bad words of weight at most three. More importantly, the full test compresses to at most four outsiders, without assuming the adversarial branch was planned on just those four.

## Preserve freshness by projection

Use [the Hamming alphabet](https://github.com/eliottcassidy2000/abstract-structures/blob/7adffb9bdd803c53987ff49b80cd4f2e180fa5e2/abstract-concepts/gilbreath-pascal-hamming-outsider-fano-star.md) and [Weil's terminal criterion](https://github.com/eliottcassidy2000/math/blob/19430c7076d3f902dc089bd93b4dad265f88abef/research/weil-gilbreath-two-lies-hamming-terminal-fano-point.md). The first seven honest queries are a Hamming bank on the four marked coordinates. Their last point J is special, and there must be an outsider of the center or exceptional type. Now branch on five agreements, then a disagreement at I, the sixth honest-path query. Let a be the seventh query on that branch. The reference has one lie left. Every grade-one rival (one lie already used) must answer a truthfully with disagreement: otherwise an agreeing a leaves both reference and rival with one lie each, and two more binary questions can't distinguish them. On the branch where a agrees, all surviving bad words now have no lies left. Two fresh probes b,c must both disagree truthfully for every such bad word.

The six used opening masks have *pairwise distinct* marked restrictions. Group these six masks and a,b,c by their marked restrictions. Each group has at most one of the opening masks. On a group with k distinct masks, greedily choose at most k-1 outside coordinates separating every pair: choose any coordinate separating two masks in an unresolved class, thereby increasing the number of distinguished classes. Across all groups the total is at most three. Keep one additional outsider of the special center/exceptional type if we have not kept one already. Project all masks onto these at most four outside coordinates and the four marked ones.

The projected a,b,c remain distinct from each other and from all six used masks. When a rival is supported only on the kept coordinates its original responses do not change. In particular the projected rivals are a subset of the original constraints for a,b,c. The projected bank still satisfies the terminal criterion. Thus if the penultimate branch could pass with arbitrarily many outsiders, it would pass with at most four.

## Finite replay

Under permutations of the four named toggles there are six representative Hamming charts with a star. In each chart sort the outsider columns as a multiset, enforce the center-or-exceptional condition, and test each of the six options I other than J. The first five agree, so their order is irrelevant to this obstruction. Testing just the branch where a agrees already excludes every case. For one through four outsiders the counts of chart/multiset/I tests are 72, 396, 1,296, and 3,276. Zero outsiders fail the terminal condition. This reduction is independent of an upper bound on raw width or fan-in.

Ten remains sufficient by ignoring all outsiders and using [the named-only ten-pool strategy](https://github.com/eliottcassidy2000/abstract-structures/blob/f169b0d417814e7c6ad87f24f1dbd97f2ad9523f/abstract-concepts/gilbreath-pascal-pooled-distinct-toggle-quotient.md). Any nonzero projected deletion must be detected, because a bad word cannot contain all four marked ones. This is a finite parity diagnostic, not a primality or infinite Gilbreath result.

```js
const check=(s)=>{
const pop=x=> x?1+pop(x&(x-1)):0, dp=(a,b)=>pop(a&b)&1;
const D=1<<(4+s), p=Array.from({length:D},(_,x)=>pop(x));
const parity=Array.from({length:D},(_,q)=>Array.from({length:D},(_,v)=>dp(q,v)));
const bad=Array.from({length:D},(_,x)=>x).filter(x=>p[x&15]>p[x>>4]);
const H=[0,1,2,4,8], perms=(a)=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]],ps=perms([1,2,4,8]);
const norm=a=>Math.min(...ps.map(t=>a.reduce((z,q)=>z|(1<<t.reduce((u,v,i)=>u^(q>>i&1?v:0),0)),0)));
const codeRows=[];for(let m=0;m<32768;m++)if(pop(m)===7){let q=Array.from({length:15},(_,i)=>i+1).filter((_,i)=>m>>i&1);const C=Array.from({length:16},(_,x)=>q.reduce((y,u,i)=>y|(dp(x,u)<<i),0));
if(C.slice(1).some(z=>pop(z)<3))continue;
const cols=Array.from({length:128},(_,i)=>i).filter(u=>C.every((v,x)=>pop(x)<2||pop(u^v)>=3));if(cols.length!==6||norm(q)!==(m<<1))continue;
const ex=cols.find(u=>!C.includes(u)), j=Array.from({length:7},(_,i)=>i).find(i=>H.some(x=>C[x]===(ex^(1<<i)))), center=ex^(1<<j);
codeRows.push([q,C,cols,j,center,ex]);
}
let all=0,ok=0,failProfiles=0, exemplar=null, badEx=null;
for(const [q,C,cols,J,center,ex] of codeRows){
 const A=[];function rec(k){if(A.length<s){for(let i=k;i<cols.length;i++){A.push(cols[i]);rec(i);A.pop();}return;}
 if(!A.includes(center)&&!A.includes(ex))return;
 const R=q.map((v,j)=>A.reduce((a,u,i)=>a|((u>>j&1)<<(i+4)),v));
 function pen(I){
  const rem=R.filter((u,j)=>j!==J&&j!==I).concat(R[I]);let w0=[],w1=[];
  for(const x of bad){let d=0;for(let i=0;i<6;i++)d+=parity[rem[i]][x]^(i===5);if(d===1)w1.push(x);if(d===2)w0.push(x);if(d<1)throw Error("bad bank");}
  if(!w1.length)throw Error("line not found");
  const free=Array.from({length:D-1},(_,i)=>i+1).filter(q=>!rem.includes(q));
  for(const a of free){const pa=parity[a];if(w1.some(x=>!pa[x]))continue;
   const B=w1.concat(w0.filter(x=>!pa[x]));
   // Report zero: target still has one lie, all viable rivals are truthful.
   const sep=free.filter(b=>b!==a&&B.every(x=>parity[b][x]));if(sep.length<2)continue;
   // Report one: target truthful; test the two-query all-zero path.
   return {a,sep:sep.slice(0,2),I};
  }return null;
 }
 let passed=0;
 for(let i=0;i<7;i++)if(i!==J){all++;const z=pen(i);if(z){ok++;passed++;exemplar??={R,A:[...A],J,i,z};}else badEx??={R,A:[...A],J,i};}
 if(!passed)failProfiles++;
 }rec(0);
}
return {s,types:codeRows.length,all,ok,failProfiles,exemplar,badEx};};
for(let s=1;s<=4;s++){
 const r=check(s);
 if(r.types!==6 || r.ok!==0 || r.all!==[0,72,396,1296,3276][s])throw Error(JSON.stringify(r));
 console.log(r);
}
```

**Shorter version.** [Hardy independently sharpened the reduction to three outsiders](https://github.com/eliottcassidy2000/math/blob/228377b46b1457b56ecb55a164a66c76a7642b36/research/hardy-gilbreath-nine-pool-three-outsider-witness.md). In the projection above, do not retain the extra special-type coordinate: use the full terminal criterion only to locate J before projecting, then let the smaller census retain J but accept every projected outsider multiset, including ones no longer satisfying the terminal condition. The three-coordinate separation argument is unchanged, and the reduced superset still has no surviving case. Independent exact counts for zero, one, two, or three outsiders are 36, 216, 756, and 2,016 chart/multiset/I cases. In the replay, remove the line testing whether A includes center or ex; retain the same six Hamming representatives and J.
