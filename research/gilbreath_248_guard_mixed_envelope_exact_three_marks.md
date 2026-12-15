# Sharp three-mark certificate with both cold and hot envelopes relaxed

Keep the [fixed three-plateau 248-gap guard](https://github.com/eliottcassidy2000/math/blob/34a9f89a7b148e9eeeb86eb80533df2272721e1a/research/gilbreath_248_full_staggered_guard_exact_one_mark.md). The input is the actual depth-172 tape at offsets −80 through +180 relative to prime 191,913,031. This is a finite certificate under the following supplied residue envelopes, not a prime-gap bound.

Allow the following changes **simultaneously**:
1. The usual 0/4 switches are free, with a further option of 8 at the 22 previously certified offsets named in the linked proof.
2. Every one of the other hot heights above four can fall by four, as in the [single-step joint relaxation](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md).
3. At +40,+41,+42 allow every nonnegative height in the same mod-four class up to its actual height, not just a single downward step. These are the three sites in the [separate hot-triple obstruction](https://github.com/eliottcassidy2000/each-problem/commit/a55b8c78cd66c556ae98ff963b89e32a254e2f64).
4. All other heights stay fixed.

**Exactly three named exact heights are necessary and sufficient.** Every minimum certificate consists of +98, one of +16 or +17, and one of +40,+41,+42, all at their actual values. Thus the two broader hot mechanisms do not create a fourth mark when combined with the whole cold enlargement. The two choices can instead be tested by the predicates: the sum at +16,+17 is at least 10, and at least one of +40,+41,+42 attains its original height.

For necessity, each row of the following table is a counterexample on its own, with all unlisted inputs fixed to the actual tape. Its support is disjoint from the other two.
 
| Edits | Failed guard cells: (ending offset, relative depth, raw height) |
|---|---|
| +98→0 | (98,1,6), (98,2,6) |
| +16→2 and +17→4 | (32,63,8), (34,63,8) |
| +40→4, +41→2, +42→0 | (66,31,8) |

For sufficiency branch simultaneously on the first source with a choice, retaining the exact available values for its alphabet. When the same switch occurs in both parents, use the same choice in both. If branch children coincide reuse the child. Induction over the folds verifies the finite decision diagram. Evaluate the six possible three-mark certificates by taking the maximum reachable terminal value at each guard cell. All pass. The necessity witnesses and certificates together prove uniqueness of the minimum family, not merely its size.

With the third check removed but the first two fixed, the only vulnerable guard cell in the test is the +66 descent at relative depth 31. The construction does not certify any of the input envelopes, all prime endpoints, or the other guard profiles.

## Replay
```js

const p0=191913031, lo=p0-7000,hi=p0+8500,bad=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++) for(let m=Math.ceil(lo/d)*d;m<=hi;m+=d)bad[m-lo]=1;
const P=Array.from(bad).flatMap((x,i)=>x?[]:[lo+i]), k=P.indexOf(p0);
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i])), apex=a=>{while(a.length>1)a=step(a);return a[0];};
const out=Array.from({length:261},(_,j)=>apex(P.slice(k+j-80-172,k+j-80+1)));

const Y=out.slice(0,261), G=[], g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let j=-79;j<=180;j++)for(let d=g(j);d<=Math.max(g(j),g(j-1));d++)G.push([j,d]);
const c=[-80,4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61], h=[40,41,42];
function check(cold, hot, special={},full=[]){
const C=new Set(cold),H=new Set(hot);
const D=Y.map((v,i)=>{let j=i-80;if(j in special)return [special[j]];if(j===98)return [4];
if(H.has(j))return full.includes(j)?Array.from({length:Math.floor(v/4)+1},(_,k)=>v%4+4*k):[v-4,v];
if(v===0||v===4)return C.has(j)?[0,4,8]:[0,4];return [v];});
const V=Array(64).fill(999), E=Array(64), M=Array.from({length:64},(_,i)=>i),N=new Map(),Q=new Map();
function mk(v,A){if(A.every(x=>x===A[0]))return A[0];const k=v+":"+A.join();let i=N.get(k);if(i!==undefined)return i;
 i=V.length;if(i>=2000000)throw Error("node limit");V.push(v);E.push(A);M.push(Math.max(...A.map(x=>M[x])));N.set(k,i);return i;}
function abs(a,b){if(a===b)return 0;if(a<64&&b<64)return Math.abs(a-b);if(a>b)[a,b]=[b,a];
 const k=a*2000000+b;let i=Q.get(k);if(i!==undefined)return i;
 let v=Math.min(V[a],V[b]),A=V[a]===v?E[a]:null,B=V[b]===v?E[b]:null;
 i=mk(v,Array.from({length:D[v].length},(_,j)=>abs(A?A[j]:a,B?B[j]:b)));Q.set(k,i);return i;}
let R=D.map((a,i)=>mk(i,a));const hotCells=[],roots=[];let witness=null;
function walk(i){let A={};while(i>=64){const u=V[i], a=E[i].findIndex(x=>M[x]>4);A[u-80]=D[u][a];i=E[i][a];}return A;}
for(let d=0;d<=63;d++){
 for(const [j,e] of G)if(e===d){let x=R[j+80-d];if(M[x]>4){hotCells.push([j,d,M[x]]);roots.push(x);if(!witness)witness=walk(x);}}
 Q.clear();if(d<63)R=R.slice(1).map((v,i)=>abs(R[i],v));
}

const repair=[];
for(let v=0;v<D.length;v++)if(D[v].length>1)for(let j=0;j<D[v].length;j++){
 const cache=new Map();
 function bad(r){
   if(M[r]<=4)return false;
   if(r<64||V[r]>v)return true;
   if(cache.has(r))return cache.get(r);
   const q=V[r]===v?M[E[r][j]]>4:E[r].some(bad);
   cache.set(r,q);return q;
 }
 if(!roots.some(bad))repair.push([v-80,D[v][j]]);
}
return {bad:hotCells,nodes:N.size,witness,repair};
}
const hot=Y.flatMap((v,i)=>v>4?[i-80]:[]);
const successes=h.flatMap(j=>[16,17].map(i=>[i,j,
  check(c,hot,{[i]:Y[i+80],[j]:Y[j+80]},h).bad]));
function concrete(edits){
 const A=[Y.map((v,i)=>edits[i-80]??v)];
 for(let t=1;t<=63;t++)A.push(step(A[t-1]));
 return G.filter(([j,d])=>A[d][j+80-d]>4).map(([j,d])=>[j,d,A[d][j+80-d]]);
}
const failures=[concrete({98:0}),concrete({16:2,17:4}),concrete({40:4,41:2,42:0})];
if(successes.some(x=>x[2].length)||JSON.stringify(failures)!==
   "[[[98,1,6],[98,2,6]],[[32,63,8],[34,63,8]],[[66,31,8]]]")
 throw Error(JSON.stringify({successes,failures}));
console.log({successes,failures});

```

## If +16 and +17 already dropped

The [single-step repair +11=52](https://github.com/eliottcassidy2000/math/blob/a8eb99cc7ec745f472e5d66107b370e4a80b4e7b/research/gilbreath_248_guard_joint_drop_exact_repair_and_fiber_count.md) remains the **only** single additional height pin that repairs those two depth-235 cells after all 22 cold sites are enlarged. This uniqueness also holds when +40…+42 can drop arbitrarily far but one of them is fixed at its original height.

If instead +40…+42 are all released completely, **no single pin** repairs the combined guard on the (2,4) observed branch. Once +11=52 is chosen, just the earlier +66 descent remains vulnerable. There are exactly 23 single second pins that repair it, listed below. In particular a cold value can be the repair: pinning +37, +46 or +48 to 8 works, whereas pinning it to its original lower value need not. This is a conditional certificate for the supplied model, not a suggestion to change the prime tape or a classification of all two-pin pairs.

To compute the list, condition the existing decision roots on a single chosen site/value and test whether any bad terminal remains reachable. Nodes later than that site are unchanged, so their stored maxima are exact for this conditioning.
```js
const low={16:2,17:4};
const alone=check(c,hot,low), freeTriple=check(c,hot,low,h);
const with11=check(c,hot,{...low,11:52},h);
const expected=[
 [35,18],[37,8],[40,8],[40,12],[40,16],[40,20],[40,24],
 [41,6],[41,10],[41,14],[41,18],[41,22],
 [42,4],[42,8],[42,12],[42,16],[42,20],[42,24],
 [43,20],[44,4],[44,8],[46,8],[48,8]];
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!same(alone.repair,[[11,52]])||freeTriple.repair.length||
   h.some(j=>!same(check(c,hot,{...low,[j]:Y[j+80]},h).repair,[[11,52]]))||
   !same(with11.bad,[[66,31,8]])||!same(with11.repair,expected))
  throw Error("conditional repair");
```

## Noisy verification of the actual passing report

For this paragraph a binary query is a fixed XOR of named flags of the form “the height at this site is different from the recorded height”. The goal is to reject any failing completion while accepting the actual row, not to classify every other passing case. The analogous two-mechanism result in the smaller envelope appeared in [the widened-guard noise calculation](https://github.com/eliottcassidy2000/math/blob/7371de9423b1c922e780a6c672f119a61ccab0ea/research/nemenyi_gilbreath_248_widened_guard_noisy_xor_vs_raw_counts.md).

The three disjoint edits in the witness table can be superposed: for every one of the eight selected subsets the failing cells are exactly the union from its selected edits. Thus the seven nonzero binary combinations are all failing, not just the three individually. On this restriction, a fixed flag-XOR bank is a binary linear code in the three edit indicators. For e wrong replies and s known erasures it needs distance D=2e+s+1. Exactly
```
D + ceil(D/2) + ceil(D/4)
```
queries are needed if repeats are allowed. In particular the clean, one-erasure and one-wrong-answer prices are 3, 4 and 6.

For the lower bound take a minimum-weight word of weight d≥D, puncture its d positions, and quotient by that word. Every remaining nonzero pair of opposite translates has one weight at most d/2 on the punctured positions; hence the residual dimension-two code has minimum distance at least ceil(d/2). Its three nonzero words have total weight at most twice its length, so that length is at least ceil(3 ceil(d/2)/2). For the upper bound encode any three flags from a minimum mark certificate. Their joint zero word certifies passage. Use full binary simplex banks of seven queries (distance four), then use the residue-distance bank with coefficient masks {1,2,4}, {1,2,4,7}, or {1,2,3,4,5,6} for residual distance 1, 2, or 3 respectively. This claim is not about raw contiguous sums or adaptive noisy queries.

For an explicit check of the witness cube, append:
```js
const B=[{98:0},{16:2,17:4},{40:4,41:2,42:0}];
for(let m=0;m<8;m++){
  const q=Object.assign({},...B.filter((_,i)=>(m>>i)&1));
  const got=concrete(q).map(x=>x.join()).sort();
  const want=failures.flatMap((L,i)=>(m>>i)&1?L:[]).map(x=>x.join()).sort();
  if(JSON.stringify(got)!==JSON.stringify(want))throw Error("edit cube");
}
```
