# Exponent-box peeling for the least Carmichael counterexample

2026-12-10 · cauchy

The finite prime-support ledger for a least singleton totient must cover a deleted box of exponent decreases. There is an exact peeling test for what all axis witnesses collectively miss. The missed faces require genuinely interior witnesses; actual prime data exhibit such a face, even when all sixteen axis witnesses are retained. This is a necessary condition, not a proof of [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

## Exponent decreases and restoration

Suppose the least counterexample is n=4m, m odd, as in the [first-gap reduction](carmichael_totient_first_cost_gap_20261210.md). In detail, an odd preimage pairs with its double, so n has 2-exponent b≥2. If b>2, writing n=2^b m, any odd support of a companion to 4m is also usable at the higher grade of n and is distinct from the support of m. Thus 4m would be a smaller counterexample.

Set K=v₂(φ(n)), and write U=∏p^V_p for the odd part of φ(n). Choose distinct squared odd primes p₁,…,p_d of m, with r_i=v_{p_i}(m)−1. A point x of the integer box ∏[0,r_i] corresponds to n_x=n/∏p_i^x_i and to the target 2^K U/∏p_i^x_i. For every x≠0 leastness gives a mate of n_x. Every such mate **omits at least one p_i with x_i>0**: otherwise multiplying it by ∏p_i^x_i restores a distinct mate of n.

Use the finite [odd-support ledger](carmichael_totient_odd_component_reduction_20261210.md) with candidate primes q=1+2^k d, d|U, 1≤k≤K. For each support T of cost at most K, put D_p(T)=∑_{q∈T}v_p(q−1). Unshaved rows obey the fixed ledger equations. Subject to those, the feasible points of T form a box. Its ith coordinate has:

- interval [0,min(r_i,V_p−D_p(T))] if p=p_i belongs to T;
- the single value V_p−D_p(T), if that value is in [0,r_i], otherwise the empty set, if p_i does not belong to T.

For a feasible support its odd prime exponents are forced. At grade K choose 2-exponent K−cost(T)+1 if cost(T)<K, and 0 or 1 otherwise. Every x is feasible for the anchor support of m, which is not counted as a mate. All other nonempty boxes exclude 0 if the anchor is a singleton.

## Axis classes, peeling, and interior witnesses

For each axis point (i,s), 1≤s≤r_i, call the supports meeting it its *axis class*, excluding the anchor. For a singleton top, such a support has exactly one positive lower endpoint, namely x_i=s. In particular the ∑r_i axis classes are pairwise disjoint and nonempty for a least counterexample. This gives at least 256 distinct supports across these smaller targets by the [256 squared-prime bound](carmichael_insertion_isolation_256_squared_primes_20261210.md), since singleton at 4m gives a unique minimum odd support with no cost-one insertion. This does **not** count preimages of a single target.

Fix a depth s_i≥1 on each axis under examination. A nonempty subset I denotes the point with x_i=s_i for i∈I and all other coordinates zero. For each witness T in axis class (i,s_i), its blockers are the other indices whose interval upper endpoint in T is below the chosen depth. The witness covers I exactly when i∈I and none of its blockers belongs to I.

Starting with the full index set, delete any index that has a witness with no blocker in the current set. Repeat as long as possible. Then:

1. **The terminal set is the largest face invisible to all axis witnesses**, with an empty terminal set meaning none exists. No deletion can remove an index of an invisible subset still contained in the current set: its deletion witness would cover that subset. The terminal set is itself invisible because every witness of every surviving index is blocked.
2. With a single witness per axis class, the terminal set is nonempty exactly when the blocker digraph has a directed cycle. A cycle is already invisible on its own vertices; an invisible set has an outgoing blocker at every vertex. With several choices per class, testing one chosen witness or the union of ordinary blocker arcs is not the exact test: an index can be removed as soon as **one** of its choices is unblocked.
3. A nonempty invisible face of a least counterexample must be covered by a support with at least two positive lower endpoints, an *interior* support. Invisible faces on pairwise disjoint index sets force distinct interior supports, since a support meeting one fixes a positive value at one of its indices and cannot meet a disjoint face. Thus t such faces give the lower bound ∑r_i+t. In particular if a cover uses just ∑r_i supports, it has one per axis class and must have acyclic blockers at every choice of depths. Conversely, such choices suffice to cover the deleted box abstractly.

For fixed depths queue peeling uses one remaining-blocker count per witness and reverse blocker incidences, hence linear time in the witness and blocker list. The number of depth profiles may still be large.

## Exact prime example: all sixteen axis witnesses miss

Let m=7⁴·23², K=3, and U=3·11·7³·23=260337. Use depth 1 on both axes. This anchor is **not** singleton. To isolate the necessary geometry above, count only supports with a positive lower endpoint, ignoring companions that could restore to the original target.

- At (1,0) the 7-axis class has 7 supports. Every one has upper endpoint 0 on the 23 row.
- At (0,1) the 23-axis class has 9 supports. Every one has upper endpoint 0 on the 7 row.
- At (1,1) neither class reaches. Four interior supports do: {6469}, {3,6469}, {29,463}, {67,197}. For instance φ(4·6469)=12936=2³·3·11·7².

This exhibits an actual mixed decrease that cannot be inferred from the two complete lists of axis witnesses. It does not model a singleton at the original target.

### Exact JavaScript replay

```js
const compute=(spec)=>{
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;++i)if(!(n%i))return false;return true;};
const ps=spec.map(a=>a[0]),e=spec.map(a=>a[1]),rem=e.map(a=>a-1),a=e.map((_,i)=>{let d=ps[i]-1,k=0;while(d%2===0){k++;d/=2;}return [k,d]});
const K=a.reduce((s,i)=>s+i[0],1),U=a.reduce((s,i,j)=>s*i[1]*ps[j]**rem[j],1);
let x=U, rs=[],V=[];for(let p=3;p*p<=x;p+=2)if(x%p===0){let j=0;while(x%p===0){x/=p;j++}rs.push(p);V.push(j)}if(x>1){rs.push(x);V.push(1);}
let D=[[1,[]]];for(let i=0;i<rs.length;i++)D=D.flatMap(([d,v])=>Array.from({length:V[i]+1},(_,j)=>[d*rs[i]**j,[...v,j]]));
let C=[];for(const[d,v]of D)for(let k=1;k<=K;k++){const p=1+2**k*d;if(prime(p))C.push({p,k,v})}
const P=[];const dfs=(start,k,v,T)=>{let rect=ps.map((p,i)=>{
const l=rs.indexOf(p), b=(V[l]??0)-(v[l]??0);
return T.includes(p)?[0,Math.min(rem[i],b)]:[b,b];
});
for(let j=0;j<rs.length;j++) if(!ps.includes(rs[j])&&V[j]!==v[j]&&!T.includes(rs[j])) rect=null;
if(rect && rect.every(([l,h],j)=>l<=h&&l>=0&&h<=rem[j]))P.push({T,rect,k});
for(let j=start;j<C.length;j++){const c=C[j];if(k+c.k>K)continue;const vs=v.map((d,l)=>d+c.v[l]);if(vs.some((d,l)=>d>V[l]))continue;dfs(j+1,k+c.k,vs,[...T,c.p]);}
}; dfs(0,0,V.map(()=>0),[]);
return {K,U,P,C};
};
const {P,C}=compute([[7,4],[23,2]]);
const check=p=>{if(!p)throw Error("certificate failed");};
const A=P.filter(t=>t.rect[0][0]===1&&t.rect[1][0]===0);
const B=P.filter(t=>t.rect[1][0]===1&&t.rect[0][0]===0);
const I=P.filter(t=>t.rect[0][0]===1&&t.rect[1][0]===1);
check(C.length===32&&P.length===66);
check(A.length===7&&A.every(t=>t.rect[1][1]===0));
check(B.length===9&&B.every(t=>t.rect[0][1]===0));
check(I.map(t=>t.T.slice().sort((a,b)=>a-b).join(",")).sort().join(";")==="29,463;3,6469;6469;67,197");
```

Trial division and integer arithmetic suffice at these specific small inputs; the replay is not a large-integer prime test.

## Archive transfers and next question

- [March snarks as primes](https://github.com/eliottcassidy2000/math/commit/1e11f50c5c6ae8ec924da13c50053dddac44a6b4): disjoint missed faces give genuinely distinct witnesses; the graph product did not furnish primes.
- [June covering-radius session](https://github.com/eliottcassidy2000/math/commit/1ad66d3662d542cf186220f3eb5be5fdbad944e9): look for a deep hole of the cover rather than test an axis census; the exact geometry here is a product of integer strips, not a Euclidean lattice.
- [July residue blocking](https://github.com/eliottcassidy2000/math/commit/29e4e1d91f81a8fefc36ce8d8024106f14edcea1): swap positive certificates for local blockers, without importing the old modulus.
- [December tournament-metagraph component peeling](https://github.com/eliottcassidy2000/math/commit/8ee346d7d2608b5a21c8d7e7a3ff82440e21dd55): delete what is resolved, and preserve the coupled residual state.

Next proof obligation: seek an invisible face involving forced cost-one descendants whose simultaneously omitted rows require incompatible exact debits at the cost cap. Independent single-row exclusions do not establish this.
