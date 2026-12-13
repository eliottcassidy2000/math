# Direct edge probes of near-minimum seam masks

Fix a *known* optimum on q=2^n named rows, with common fiber direction K of dimension k=n−3. Probe one edge at a time and compare its bad/good label to this baseline. There are two one-row edit types:
- **Cheap:** covector d nonzero on K, the [second-cost type](https://github.com/eliottcassidy2000/math/commit/f7dc376776b220795485682da840dddc973c0868).
- **Transverse:** nonzero d vanishing on K, the [third-cost type](https://github.com/eliottcassidy2000/math/commit/1af52303d49a6197677ae9818b19c2d9c040ef3e).

The exact worst-case budgets to detect one promised edit versus the unchanged optimum are respectively **qk/2** and **3q/2**. These are also the deterministic adaptive worst cases. They differ from [queries for paired affine-half totals](https://github.com/eliottcassidy2000/math/blob/005fc751e5f19b08163055c1d350693cbf5079b5/research/ramanujan_additive_seam_named_half_first_hit_query_budget_20261213.md), which give a stronger measurement but need not assume the optimum is known. For up to two cheap edits there is an additional local cancellation condition, including the shared bad-edge cancellation at the [sixth cost](https://github.com/eliottcassidy2000/math/commit/5d024b34ce972506c82f2de86ae214a1c7870d04).

## One edit: an exact local-span criterion

A fixed bank is a simple graph of queried pairs. At v let S_v be the span of its incident directions. An edit d at v is missed iff d vanishes on S_v. For cheap edits the bank detects every possibility iff S_v contains K at each v: the equivalent dual condition is S_v⊥⊆K⊥. Each vertex therefore needs degree at least k. Taking the Cayley graph of a basis of K meets this exactly. For transverse edits the criterion is instead that S_v map onto the three-dimensional quotient V/K. Three lifts of a quotient basis give a degree-three Cayley graph, which is optimal by the same degree lower bound. In the deterministic adaptive problem the unchanged mask follows the all-zero comparison path; that path must already be a valid fixed detecting bank. Thus there is no adaptive improvement for worst-case detection against a known unchanged baseline.

## Two cheap edits: cancelling a single shared edge

Assume all one-edit possibilities have nonempty signatures. The signatures of edits at distinct v,w can cancel entirely iff each signature consists of just the shared tested edge vw. They share no other possible coordinate. This is a necessary and sufficient additional condition to detect **every nonempty set of at most two cheap edits**.

In particular vertices of minimum degree k cannot be adjacent in a valid bank: such a vertex has exactly a basis of K for its incident directions, and each incident edge can be the sole changed coordinate of a cheap covector. If there are a degree-k vertices, total degree is at least both k a+(k+1)(q−a) and 2k a, by their independence. Optimizing gives at least **ceil(qk(k+1)/(2k+1))** probes. A Cayley bank from a K basis and the sum of its basis vectors makes every local signature even and nonzero, giving at most **q(k+1)/2** probes for k≥2. For even k there is a smaller bank: start with the basis graph, and add the sum-of-basis matching only on the odd-parity side within each K-coset. The sum stays in that side because k is even; there every nonempty signature now has size at least two, and the other side is independent. Its exact size is **q(2k+1)/4**. These two-edit bounds are not claimed equal in general. The potential cancelling degree-k adjacent pair is within a K-coset, consistent with the sixth-cost interaction.

## Third-type fixed-bank recovery bounds

If the task is to recover the unchanged/edited choice and, when edited, both v and d, the transversal degree-three criterion alone is not enough. Any two adjacent degree-three vertices can give the same singleton changed edge under distinct transverse edits. Thus the degree-three vertices must be independent, and the preceding degree argument with k=3 gives **ceil(12q/7)** as a lower bound. An upper bound of **2q** follows from four Cayley directions representing three independent quotient vectors and their sum. Every changed signature has at least two distinct edges of one star, which identifies v by their unique common endpoint. The three basis labels then identify d. These are fixed-bank recovery bounds, whereas the exact 3q/2 figure is for detection.

This translates the spatial seam defect to linear observability at each named row plus a single shared-edge cancellation. In the old [marked tiling coset law](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md), the marked coordinate chart similarly separates retained and transverse data; its reflection defect is not the one-row edit studied here.

## Replay of the constructive banks

The proof is algebraic at arbitrary rank. The replay below checks all one-star signatures of the proposed banks at four small ranks and verifies uniqueness in the four-direction transverse recovery bank.

```js

const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const unit=n=>Array.from({length:n},(_,i)=>1<<i);
function replay(n){
 const q=1<<n, K=unit(n).slice(3), k=K.length;
 function build(g){let E=[];for(const b of g)for(let v=0;v<q;v++)if(v<(v^b))E.push([v,v^b,b]);return E;}
 function signature(E,v,d){const Y=[];for(let i=0;i<E.length;i++){const [x,y,b]=E[i];if((v===x||v===y)&&parity(d&b))Y.push(i);}return Y;}
 const B=build(K),P=build([...K,K.reduce((x,y)=>x^y,0)]),D=build([1,2,4]),R=build([1,2,4,7]);
 const odd=k&1,T=odd?null:[...B,...P.slice(B.length).filter(([v])=>parity(v>>3)===1)];
 if(B.length!==q*k/2||D.length!==3*q/2||R.length!==2*q||P.length!==(k+1)*q/2||T&&T.length!==(2*k+1)*q/4)throw Error('size');
 const seen=new Set();
 for(let v=0;v<q;v++)for(let d=1;d<8;d++){
  if(!signature(D,v,d).length)throw Error('third miss');
  const sig=signature(R,v,d);if(sig.length<2||seen.has(sig.join()))throw Error('third recovery');seen.add(sig.join());
 }
 for(let v=0;v<q;v++)for(let d=8;d<q;d++){
   if(!signature(B,v,d).length||signature(P,v,d).length<2)throw Error('cheap coverage');
   if(T){const e=signature(T,v,d);if(!e.length||(parity(v>>3)&&e.length<2))throw Error('mixed coverage');}
 }
 // On the mixed bank, singleton signatures can occur only at the low side;
 // distinct low-side stars are disjoint because no bank edges join them.
 return [q,B.length,D.length,R.length,P.length,T?.length??null];
}
console.log([5,6,7,8].map(replay));

```
