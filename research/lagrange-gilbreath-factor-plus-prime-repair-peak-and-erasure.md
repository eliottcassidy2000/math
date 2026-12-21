# A single divisor repairs the expensive Gilbreath branch; seven checks protect against one erasure

**FINITE-EXACT**, same two-anchor mod-4 panel, wheel cutoff 2,909, same window [967754,968226]. No new global cutoff.

[Gauss's eleven unindexed primes](https://github.com/eliottcassidy2000/math/blob/d79ee6652f6f4d2bc2f1a3a30c9718a83372b9e2/research/gauss-gilbreath-peak-unindexed-prime-bank-width61.md) give width 61, and [Euler](https://github.com/eliottcassidy2000/math/blob/2715d131ebb6e1fe75bc27816d2327284e050a55/research/gilbreath-peak-unindexed-eleven-global-minimum.md) proved eleven is optimal for rejecting the assignment 14,957,573 at rank 968,185 **using only positive prime witnesses**. A check on a different rank is cheaper: the bad assignment forces its preceding value to be 14,957,561, the only feasible value below it in the mod-4 menu at rank 968,184. But 14,957,561 = 3307×4523. The bad value itself is prime; its *predecessor* is not. This one unindexed composite exclusion cuts width from 2,359 to **530**, with coalescence at row **101** rather than 139. It does not reach width 61.

## Exact two-kind optimum for one missing check

Use the same forced interval [968183,968209] as Euler. Allow one action to include an actual unindexed prime, or to exclude one named composite by a checked divisor. An erasure deletes that entire action; wrong reports, repeated checks at one site, and global modular screens are not in this budget.

At each layered candidate position carry the inclusion-minimal sets of actions that its prefix contradicts. An edge contradicts prime checks strictly between the consecutive vertices, and the target vertex contradicts its composite exclusion if it is composite. These sets union with the continuation, so a superset is unnecessary when both prefixes end at the same vertex and rank. There are **164** minimal action sets for the expensive assignment. Every one contains the composite 14,957,561. Five have exactly two elements: that composite paired with one each of 14,957,633; 14,957,653; 14,957,681; 14,957,729; 14,957,737.

To survive one erasure, every bad path must contradict at least two chosen actions. The five pairs force all six named checks above; those six alone fail on 159 of the minimal masks. Exactly two possible seventh checks hit all remaining under-covered masks, both composite exclusions: 14,957,581 = 3433×4357 and 14,957,699 = 3547×4217. Thus **seven** is optimal, with exactly two optimum banks. Two erasures are impossible with this menu of checks, due to a two-element mask. If only one composite check is allowed, it must be 14,957,561 and dropping it leaves the exact eleven-prime problem; eleven prime checks plus that composite also suffice. For uniform costs per type, the one-erasure Pareto choices are (five primes, two composites) and (eleven primes, one composite).

In the full fold replay using 14,957,581 as the seventh check, peak width is 182 with all seven checks, and at most **209 with any one erased**. Every tested erasure branch coalesces at row 90. Seven is a lower bound for rejecting the named assignment robustly, **not** for achieving any particular width by all possible means.

## Replay

Use the candidate and NFA helpers in the [bidirectional wheel source](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md), with the guards below before forming a raw edge. The short mask check includes the actual rank menus obtained with cutoff 2909; use the same setup with [the published raw normalization](https://github.com/eliottcassidy2000/math/blob/2765d8a0298021ac4bd6d7a1be8373d5f9e350f3/research/lagrange-gilbreath-semantic-splits-by-synchronized-tensor-gram.md#real-2909-wheel-result-one-retaining-pair-preserves-a-rank-one-count-transfer) to reconstruct them.

```js
const input={"menus":[[14957519],[14957561,14957573,14957581,14957633],[14957573],[14957581,14957633,14957653,14957681],[14957633,14957653,14957681,14957729],[14957653,14957681,14957729,14957737],[14957681,14957729,14957737,14957741],[14957699,14957759,14957771],[14957729,14957737,14957741,14957801,14957809,14957821],[14957737,14957741,14957801,14957809,14957821,14957837],[14957741,14957801,14957809,14957821,14957837,14957849],[14957759,14957771,14957827,14957863],[14957801,14957809,14957821,14957837,14957849,14957893],[14957809,14957821,14957837,14957849,14957893,14957897],[14957827,14957863,14957947,14958007],[14957837,14957849,14957893,14957897,14958017],[14957863,14957947,14958007,14958019],[14957893,14957897,14958017,14958029],[14957897,14958017,14958029,14958037],[14957947,14958007,14958019,14958043],[14958017,14958029,14958037,14958049],[14958019,14958043,14958059],[14958029,14958037,14958049,14958061],[14958043,14958059,14958103,14958107],[14958059,14958103,14958107,14958127],[14958103,14958107,14958127,14958131],[14958133]],"C":[14957561,14957581,14957699,14957741,14957759,14957801,14957827,14957837,14958007,14958131],"pr":[14957519,14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958133],"l":968183,"r":968185,"h":968209,"v":14957573};
const classes=(z)=>{
 const {menus,C,pr}=z, P=pr.slice(1,-1),sites=[...P,...C], k=P.length;
 const action=new Map(sites.map((x,i)=>[x,1n<<BigInt(i)])), Q=new Set(C);
 function add(L,m){if(L.some(x=>(m&x)===x))return;for(let j=L.length-1;j>=0;j--)if((L[j]&m)===m)L.splice(j,1);L.push(m);}
 let R=new Map([[menus[0][0],[0n]]]),peak=1,maxTotal=1;
 for(let t=1;t<menus.length;t++){
 const S=new Map();for(const y of menus[t]){
 const L=[];for(const [x,U]of R)if(x<y){
 let m=Q.has(y)?action.get(y):0n;
 for(const a of P)if(a>x&&a<y)m|=action.get(a);
 for(const u of U)add(L,u|m);
 }if(L.length)S.set(y,L);peak=Math.max(peak,L.length);
 }R=S;maxTotal=Math.max(maxTotal,[...R.values()].reduce((n,v)=>n+v.length,0));
 }
 return {P,C,sites,F:[...R.values()].flat(),peak,maxTotal,k};
};
const {F,sites}=classes(input);
const pop=m=>{let n=0;for(;m;m&=m-1n)n++;return n};
const forced=F.filter(x=>pop(x)===2).reduce((a,b)=>a|b,0n);
const tail=F.filter(x=>pop(x&forced)<2);
const seventh=tail.reduce((a,x)=>a&x,~forced);
const bits=m=>sites.filter((_,i)=>(m>>BigInt(i))&1n);
if(F.length!==164||pop(forced)!==6||tail.length!==159||
 String(bits(seventh))!=="14957581,14957699"||
 String(bits(F.reduce((a,b)=>a&b)))!=="14957561")throw Error("mask proof");
console.log(bits(forced),bits(seventh));
```

In make() append these two conditions to the raw edge test (position j to y):
```js
!(z.banned||[]).includes(C[y]) &&
(z.witnesses||[]).every(w=>w<=C[j]||w>=C[y])
```
Then append the following function body with panel() from the linked raw normalization. Run with the same suffix/prefix fixed-point reduction as the width-61 certificate.

```js
const z=panel(), l=967754,h=968226;
function trim(G){
 const out=Array(G.length);let ids=G.at(-1).map(()=>0);out[G.length-1]=[[]];
 for(let i=G.length-2;i>=0;i--){let a=[],m=[];for(let j=0;j<G[i].length;j++){const p=G[i][j].filter(([,k])=>ids[k]>=0).map(([v,k])=>[v,ids[k]]);m[j]=p.length?a.length:-1;if(p.length)a.push(p);}ids=m;out[i]=a;}
 return out;
}
function get(witnesses,banned){
 let G=reduce(trim(make({...z,witnesses,banned},l,h)),2);
 let peak=0,at=0,t=0;
 for(;t<=168;t++){
 const w=count(G).width;if(w>peak){peak=w;at=t;}
 if(singleton(G))return {peak,at,t};
 G=reduce(foldNFA(G,60000),2);
 }
 throw Error('not closed');
}
const sites=[14957633,14957653,14957681,14957729,14957737,14957561,14957581];
const schedule=[[],[14957561],sites,...sites.map((_,j)=>sites.filter((_,k)=>k!==j))];
return schedule.map(s=>[s,get(s.filter(q=>q!==14957561&&q!==14957581),s.filter(q=>q===14957561||q===14957581))]);
```
