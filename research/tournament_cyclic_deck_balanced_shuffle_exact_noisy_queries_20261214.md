# Exact noisy comparison budgets for balanced tournament shuffles

Condition on the complete, uncorrupted cyclic-triple deck and the oriented blocks in the [shuffle-fiber theorem](https://github.com/eliottcassidy2000/math/commit/d1060649fc18cde951d480c5a8f62e1e398fdda3). Additional individual arc queries may suffer at most s unknown wrong replies and e known erasures, in total; queries may be repeated. A quotient comparison is one coordinate, including all equivalent arcs across the corresponding pair of module children. This is not a model in which a physical arc is permanently corrupted on every reread.

For a shuffle of two chains of lengths a,b>0 with |a−b|≤1, the exact worst-case adaptive cost is
```
(s+1)(a+b−1) + s + e.
```
A fixed batch takes exactly ab(2s+e+1) reads, and this fixed formula holds even with unequal lengths. For a product of independent balanced gaps and independent free prime bits, replace a+b−1 by the sum of the corresponding clean costs (one per free bit); the +s+e is still paid just once. Thus on the empty two-pair K₄ deck one unknown wrong reply costs 7 adaptive reads or 12 fixed, and one wrong plus one erasure costs 8 adaptive or 16 fixed.

Use the [anchored cut atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4df4a4028ba0832d61b271d404db0d036d2d88d4) to distinguish which deck is supplied, and the [Fermat phase code](https://github.com/eliottcassidy2000/abstract-structures/commit/640814141d367603e74df3dc7ac1ca55147d4ffd) as a contrasting fixed-read model: a dense code has intrinsic redundancy, whereas a shuffle fiber has pairs differing in only one coordinate. For the classical clean merging setup, see [Li, Sun and Zhang](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ISAAC.2016.51); the argument below only needs the standard head merge and the alternating witness, not the broader clean size-ratio theorem.

## A general noisy decision-tree lemma

Suppose a finite binary-coordinate family has a distinguished word X with C different single-coordinate neighbors, meaning each neighbor disagrees with X on just one of C different query coordinates. Suppose also there is a clean adaptive decision tree of depth at most C. If C>0, the noisy optimum is exactly (s+1)C+s+e.

**Upper bound.** Simulate the clean tree. For each logical query, repeat until either bit has been seen s+1 times, ignoring erasures. That bit is true, since a wrong bit cannot occur more than s times globally. Every settled logical query costs exactly s+1 truthful answers. There are at most C such queries, and at most s wrong replies and e erasures across the whole simulation.

**Lower bound.** Give e erasures first; a nontrivial family cannot be decoded on just those replies. Then follow the truthful transcript of X. Each of the C coordinates must be queried at least s+1 times on this transcript, because otherwise its one-coordinate neighbor can mimic the entire transcript using at most s lies. Plan to switch from truthful answers just before the step on which the *last* of the C coordinates receives its (s+1)-th query. There have already been at least (s+1)C−1 nonerased replies. At that step, and on the next s−1 queries to that final coordinate, answer opposite to X. On other coordinates keep giving their common truthful answer. During these s opposite replies, X remains possible with at most s lies, and the one-coordinate neighbor also remains possible (it paid its s lies earlier). A further query is necessary to choose between them. Including the initial erasures gives (s+1)C+s+e. When s=0, use the original truthful-transcript bound. This argument applies to deterministic exact recovery, or randomized recovery with zero error under a worst-case bound on all paths.

Without assuming a clean tree of depth C, the lower bound just proved still applies, and the upper bound uses the actual clean tree depth Q instead of C. A singleton family takes zero reads; the adversary bound is not for that case.

## Apply the lemma to the modular-tree factors

The standard merge of two known orders uses at most a+b−1 comparisons. In a balanced gap, take an alternating shuffle. All a+b−1 adjacent pairs are cross-chain, and interchanging any one yields a valid neighbor changing just that coordinate. Across independent factors we can choose all these witnesses simultaneously and run clean merges serially. Free prime bits add one read and one single-coordinate neighbor apiece. The same lemma therefore adds the budgets without paying the s tie-breaking replies separately in each gap.

For fixed reads, every pair of different cross-chain children in a gap can be made adjacent in some shuffle (take their strict same-chain predecessors first). Swapping those adjacent children changes only their quotient comparison. Therefore every quotient coordinate in the gap must be read at least 2s+e+1 times. These counts also suffice by ordinary coordinatewise decoding. The same proof works for all incomparable child pairs in an arbitrary linear-node poset, and separately one coordinate per free prime flip. If arc multiplicities within a quotient class are large, reads may be distributed among its equivalent arcs; that does not turn one read into evidence about two quotient comparisons.

Unequal shuffles still have a witness with C=min(a+b−1,2 min(a,b)) single-coordinate neighbors by maximizing color transitions. The resulting lower bound need not match the upper bound: for inserting one child in a long chain, the clean problem is an ordered search, not forced to walk linearly.

## Exact small decision-tree replay

The state records the smallest number of lies used by each candidate on the current transcript. An erasure consumes its own budget and leaves those counts unchanged. These checks verify that one fewer read fails and the displayed optimum succeeds, including a product with a free bit.
```js
function words(a,b){
 const W=[];
 function dfs(i,j,mask){
  if(i===a||j===b){
   for(let k=i;k<a;k++)for(let q=j;q<b;q++)mask|=1<<(k*b+q);
   W.push(mask);return;
  }
  let m=mask;for(let q=j;q<b;q++)m|=1<<(i*b+q);
  dfs(i+1,j,m);dfs(i,j+1,mask);
 }dfs(0,0,0);
 return W;
}
function solve(W,k,s,e,upper){
 const mem=new Map();
 function can(A,q,r){
  if(A.filter(v=>v<=s).length<=1)return true;
  if(q<=0)return false;
  const k0=A.join()+"/"+q+"/"+r;
  if(mem.has(k0))return mem.get(k0);
  if(r&&!can(A,q-1,r-1)){mem.set(k0,false);return false;}
  for(let i=0;i<k;i++){
   const upd=b=>A.map((v,j)=>Math.min(s+1,v+Number(((W[j]>>i)&1)!==b)));
   if(can(upd(0),q-1,r)&&can(upd(1),q-1,r)){mem.set(k0,true);return true;}
  }
  mem.set(k0,false);return false;
 }
 const A=W.map(()=>0);
 if(!can(A,upper,e)||can(A,upper-1,e))throw Error([W,k,s,e,upper]);
 return mem.size;
}
let checks=0;
for(const [a,b] of [[1,1],[1,2],[2,2],[2,3],[3,3]])for(const s of [0,1,2])for(const e of [0,1]){
 if(a+b>5&&s>1)continue;
 solve(words(a,b),a*b,s,e,(s+1)*(a+b-1)+s+e);checks++;
}
for(const [s,e] of [[0,0],[1,0],[1,1],[2,0]]){
 const W=words(1,2).flatMap(w=>[w,w|4]);
 solve(W,3,s,e,(s+1)*3+s+e);checks++;
}
if(checks!==32)throw Error(checks);
```
