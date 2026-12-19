# Exact carry: loosening endpoint reads can create two-cut synergy

In the cap-36, five-row, 8,192-gap panel of the [exact pivot classification](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md), fix the true first 44 half-gaps and the exact endpoint at 1985. A bad tape means a complete tape that violates the wall in the startup portion tested by that panel. Now allow later upper reads to accept endpoint excess up to a common tolerance.

**In prime-coordinate units**, the least tolerance at either cut 4826 or 4828 alone is **112**, and it is also **112** at cut 5007 alone. But either pair `{4826,5007}` or `{4828,5007}` requires **128**. Thus at tolerance 112 each single read still admits a full bad tape, while either pair rejects all of them. Among the six addresses 1986, 1987, 1988, 4826, 4828, 5007, these are exactly the inclusion-minimal rejecting banks at that tolerance.

This is a common-witness result, not a change to the zero-slack 69-cut classification. At zero slack there is a tape that passes all individually passable later reads. Positive calibration slack can admit competing individual witnesses with no common witness.

## Certificate

Use half-gap units internally (divide the stated tolerances by two). The first 44 gaps and exact pivot leave one bad-capable shallow state, with zero endpoint excess. Expand its forward state sets through cut 8192 and mark the states in each layer with a full continuation. Within one state keep only the minimum carried excess: every future arc adds the same increment to all histories in that state and every later test is an upper bound. Consequently replacing a history by a smaller carry cannot discard a feasible full witness. Backward support makes every accepted final state at the last selected cut a witness to full completion.

All excesses are multiples of 8 in half-gap units because the candidate input at every cut shares its observed residue modulo 8 with the true input. The computed singleton minima in these units are `16,32,48,56,56,56`, in the address order above. The DP rejects both pairs at 56 and accepts both at 64, so there is no intermediate possibility. The census checks all 63 nonempty subsets of the six addresses.

The same-state splice behind the zero-slack theorem is the relevant distinction: repeated endpoint reads only act as independent constraints when they force different histories, not just distinct addresses. See also the [rooted tournament observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) for the archive's related distinction between a shared contact and repeated reports. This does not assert a bound for unrestricted prime inputs.

## Replay

Paste the following after the definitions and before `const cache=new Map();` in the linked pivot replay, replacing the old invocation code from that line onward.

~~~js
const M=1985,T=earlyBits(44).P;
let P=new Map(T);
for(let n=cut+1;n<=M;n++){
  let Q=new Map(),u0=(actual[n-1]&7)||8;
  for(let [a,v] of P)arcs(a,n,(b,u)=>{
   let x=(v<<BigInt((u-u0)/8))&(n===M?bits[n]:mask);
   if(x)Q.set(b,(Q.get(b)??0n)|x);
  });P=Q;
}
if(P.size!==1)throw Error("state"); let id=[...P.keys()][0];
const f=[new Map([[id,0]])];
function advance(Q,n,limit=Infinity,back=null){
 const R=new Map(); for(const [a,v] of Q) arcs(a,n,(b,u)=>{
  let z=v+u-actual[n-1];if(z<=limit&&(!back||back.has(b))&&z<(R.get(b)??Infinity))R.set(b,z)
 });return R;
}
let F=f[0];for(let n=M+1;n<=N;n++){F=advance(F,n);f[n-M]=F;}
const B=[],margins=[];B[N]=new Set(F.keys());
for(let n=N;n>M;n--){ margins[n]=Math.min(...[...f[n-M]].filter(([a])=>B[n].has(a)).map(x=>x[1]));
 const Z=new Set();for(const a of f[n-M-1].keys())arcs(a,n,b=>{if(B[n].has(b))Z.add(a)});B[n-1]=Z;
}

const bank=[1986,1987,1988,4826,4828,5007], out=[];
for(let k=1;k<(1<<bank.length);k++){
 const cuts=bank.filter((_,i)=>(k>>i)&1), last=cuts.at(-1);
 let R=f[0];for(let n=M+1;n<=last;n++)R=advance(R,n,cuts.includes(n)?56:Infinity,B[n]);
 if(!R.size)out.push(k);
}
const min=out.filter(k=>!out.some(j=>j!==k&&(k&j)===j)).map(k=>bank.filter((_,i)=>(k>>i)&1));
const pairs=min.map(cuts=>{let rr=[];for(let cap of [48,56,64,72,80]){
 let R=f[0];for(let n=M+1;n<=cuts.at(-1);n++)R=advance(R,n,cuts.includes(n)?cap:Infinity,B[n]);
 rr.push([cap,R.size>0]);
}return [cuts,rr]});
const result={min,pairs,margins:bank.map(t=>[t,margins[t]])};
const expected=[[4826,5007],[4828,5007]];
if(JSON.stringify(min)!==JSON.stringify(expected) ||
 pairs.some(([,r])=>JSON.stringify(r)!=="[[48,false],[56,false],[64,true],[72,true],[80,true]]") ||
 JSON.stringify(result.margins)!=="[[1986,16],[1987,32],[1988,48],[4826,56],[4828,56],[5007,56]]")
 throw Error(JSON.stringify(result));
console.log(JSON.stringify(result));
~~~
