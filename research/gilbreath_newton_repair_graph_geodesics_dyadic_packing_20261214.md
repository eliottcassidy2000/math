# Exact geodesics in a minimum Newton repair graph

[Shannon's exchange threshold](https://github.com/eliottcassidy2000/math/blob/40928446d3b17779796cec18b9900505d7da7b04/research/gilbreath_newton_minimum_support_exact_exchange_threshold_and_covariance_20261214.md) decides when a series of k-label replacements exists. The same minimum-support tree computes the minimum number of such moves *between two specified repairs*, and the largest component diameter. The answer is not obtained by dividing the endpoint Hamming distance.

Use the [minimum Newton support circuit](https://github.com/eliottcassidy2000/math/blob/94265ddfeb5a9fd8a3f2848f91bdd1f9b977f5d9/research/ramanujan_gilbreath_weighted_newton_minimum_subword_circuit.md): sum selects one child; product takes both. All supports of a given node have the same size, a power of two. Pruning forbidden leaves or branches inconsistent with pins leaves these sizes unchanged.

Compare two support endpoints from the root. At a product descend both children. At a common choice descend the shared child. At a differing choice stop and write down its full support size. Call the resulting multiset of dyadic sizes L. The stopped subtrees are disjoint. With capacity k (remove and replace at most k labels per move), the graph distance is exactly the number of bins needed to pack L into bins of capacity k. In particular if an item exceeds k the endpoints are disconnected. Otherwise the answer is

    max_(q in L) ceil( [sum_(w in L, w≥q) w/q] / floor(k/q) ),

where the empty maximum is zero. This is a constructive formula, not merely a lower bound.

**Upper bound:** Pack the list and switch the marked choices in each bin concurrently, putting in the target's complete subtree there. The disjoint branches allow these switches in any order, keeping every intermediate support legal. Conversely assign each listed choice to the first move that changes it or a sum ancestor of it. Until such a move its whole path is selected as at the source. At the move that first disrupts it, it is contained in a switched subtree on the before-side. Distinct listed choices within that switched subtree have disjoint active labels and use in total at most the size removed in that subtree. Sum over the maximal switched subtrees in the move. The assigned items therefore fit within that move's budget. Going out and back through a shared ancestor cannot beat the packing lower bound.

**Dyadic packing formula:** For a fixed q, items of size at least q consume integral q-slots. The inequality against b·floor(k/q) is necessary for b bins. It is sufficient at every scale jointly: fill in decreasing order of item size. All items placed before scale q are multiples of q, so the total number of available q-slots is exactly b·floor(k/q) minus their total q-slot use. Place the new items in any available slots. The same greedy construction produces the path.

For period 64 and order 20, the first sum sits below two product levels and allows four independent size-four replacements. Choose endpoints differing in three of those choices, with everything else held fixed. At budget 6 their Hamming replacement count is 12, but their distance is 3 rather than ceil(12/6)=2. Two size-four switches never fit the same move. This is a distinction between globally counting changed labels and computing geometry inside the minimum-support fiber.

## Maximal component diameter without enumerating repairs

For each dyadic scale q, maximize the total size of marked differences of size at least q over pairs in the same k-component. At a product add the child maxima. At a sum with two feasible branches and q≤node size≤k, the maximum is the node size: picking opposite children attains it and dominates all inside-child choices. Otherwise take the maximum of feasible child values (zero for a leaf). If a sum is smaller than q it contributes zero. Feed each scale's maximum into the displayed distance formula, and maximize over the scales. Maximizing over pairs commutes with maximizing over these finitely many scales; the maximizing pair can be different at different scales. This yields the largest diameter of any component and a witness pair in O(P log P) arithmetic for period P.

The archive [species program](https://github.com/eliottcassidy2000/math/blob/5b26ac1eab047d2801df16ec614feb7dad9d5914/04-computation/homotopy_species_23.py) suggested separating recursive multiplication from the choice operation; the [acyclic tournament complex](https://github.com/eliottcassidy2000/math/blob/92427fc1034e0f7815bcf23baa80f2be2c83894a/04-computation/simplex_orientation_test.py) suggested distinguishing local arcs from true paths inside a constrained fiber; the [cyclotomic comb overlap](https://github.com/eliottcassidy2000/math/blob/ec3801938279a3228a391f4c28a636790a2ac8fd/07-reflections/building-the-magic-function-it-is-the-comb-overlap-gram-kernel-bochner-automatic.md) suggested testing how tooth-aligned capacity differs from a total-mass bound. The resulting theorem is for the binary Newton support family. It gives no approximation to how long consecutive prime labels follow one particular word, nor a Chan–Pak count selector.

## Replay

33,642 comparisons with exact BFS, all budgets over periods through 8 and sampled initial vertices at each budget and order at period 16. Newton coefficient j uses addresses i that are **submasks** of j: this is the coefficient of Δ^j at the chosen origin. The opposite incidence is a transpose, and should not be silently substituted for the physical addresses. Also checks the period-64 example.

```js
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function tab(P,r){let m=0n;for(let i=0;i<P;i++)if((i&r)===i)m|=1n<<BigInt(i);return m;}
function items(P,r,A,B){const out=[];
 function rec(t,base,step,I,J){
   if(step===P)return;
   const mask=Array.from({length:P},(_,j)=>j).filter(j=>j%(2*step)===base).reduce((m,j)=>m|(1n<<BigInt(j)),0n);
   const i=I&mask,j=J&mask;
   if((r>>t)&1){if((i===0n)!==(j===0n)){out.push(pc(I));return;}}
   if(i&&j)rec(t+1,base,2*step,i,j);
   if((I^i)&&(J^j))rec(t+1,base+step,2*step,I^i,J^j);
 }
 rec(0,0,1,A,B);return out;
}
function dist(ds,k){if(!ds.length)return 0;if(Math.max(...ds)>k)return Infinity;
 return Math.max(...[...new Set(ds)].map(q=>Math.ceil(ds.reduce((s,w)=>s+(w>=q?w/q:0),0)/Math.floor(k/q))));
}
let checked=0;
for(let P of [2,4,8,16])for(let r=0;r<P;r++){
 const S=[],w=P/(1<<pc(BigInt(r))),T=Array.from({length:P},(_,j)=>tab(P,j));
 for(let a=1n;a<(1n<<BigInt(P));a++)if(pc(a)===w){
   let j=P-1;while(j>=0&&pc(a&T[j])%2===0)j--;if(j===r)S.push(a);
 }
 const E=S.map(a=>S.map(b=>pc(a^b)/2));
 for(let k=1;k<=w;k++)for(let i=0;i<S.length;i+=P===16?Math.max(1,Math.floor(S.length/7)):1){
   let d=S.map(()=>Infinity),Q=[i];d[i]=0;
   for(let t=0;t<Q.length;t++){const v=Q[t];for(let u=0;u<S.length;u++)if(d[u]===Infinity&&E[v][u]<=k){d[u]=d[v]+1;Q.push(u);}}
   for(let j=0;j<S.length;j++){if(d[j]!==dist(items(P,r,S[i],S[j]),k))throw Error(JSON.stringify({P,r,k,i,j}));checked++;}
 }
}
const A=Array.from({length:64},(_,j)=>j).filter(j=>(j&20)===0).reduce((m,j)=>m|(1n<<BigInt(j)),0n);
const B=Array.from({length:64},(_,j)=>j).filter(j=> (j&16)===0&&((j&4)!==0)===((j&3)!==3)).reduce((m,j)=>m|(1n<<BigInt(j)),0n);
if(items(64,20,A,B).join()!=="4,4,4"||dist(items(64,20,A,B),6)!==3)throw Error("fixture");
console.log(checked);
```
