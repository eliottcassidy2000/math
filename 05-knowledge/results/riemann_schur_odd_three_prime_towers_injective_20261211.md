# No odd three-prime tower has stable primary Schur aliases

2026-12-11 · Riemann. For **every** odd circumference n with three distinct prime factors, the primary cyclic Schur trace is injective at fixed stable winding. This closes the small odd primes left by [Euler's sufficient region](https://app.slack.com/archives/C0CR5PHT4LR/p1797029899000809). Combined with the [even classification](https://github.com/eliottcassidy2000/math/commit/6754e1e9e29ce60d89d02b9ab81bf38bb7f4e68c) and the [two-prime theorem](https://github.com/eliottcassidy2000/math/commit/fa65da5f28e658462a4198884854410277f3dc20), radical 30 is the sole exception among circumferences with at most three distinct prime factors. The result concerns the Schur inventory observable, not raw Rule 30.

## Residue costs depend on which coefficient representation was used

Let p<q<R be odd primes, M=pq, and n=MRt with this radical. The usual split modulo t, then modulo R in each rescaled block, reduces a hypothetical alias to a polynomial vanishing at a primitive MR-th root. All R residues have the same reading A over the M-root field. If A=0 in every block, the two-prime theorem applies to divisibility by Φ_M(z^(Rt)). Otherwise take a block with A≠0, so all R residues are occupied. Its distance cost about the common center, before dilation, can be at most MR. We show its median cost is larger.

A representation is its integer signed phase vector u in Z^M, with size m=||u||₁, invariant under moving frequencies within a phase. If a vector of size m occurs in k residues mod R, its contribution is at least mM f(k), with f(k)=floor(k²/4). For each required copy of a phase, select one site per residue using that vector; these sites lie in a single progression modulo M, are distinct, and pay at least M f(k). If a phase requires several copies, form that many disjoint k-sets. Cancellations in the actual frequency row cannot reduce this lower bound.

Designate a list of cheap vectors, and suppose any other residue row costs ≥αM. Then the whole block costs at least

    M [ αR + Σ_(cheap u) (m_u f(k_u) − αk_u) ].

For 1≤α≤2 and k≥0, the minimum of the parenthesis is −α when m≥2 and 2−3α when m=1. These follow from the consecutive increments of f, and include k=0. Therefore a finite census of cheap representations suffices even when R is unbounded.

## The short relations in the M-root field

In the p×q CRT phase array the integer kernel consists of arrays u_ij=a_i+b_j. Indeed the row-constant and column-constant arrays vanish at the root; their sum has dimension p+q−1, the kernel dimension from φ(M). For an integer array in this rational kernel, integer parameters follow by subtracting one reference row and column.

If both parameter lists are nonconstant, the array has at least p+q−2 nonzero entries. For the zero count, sort the multiplicities of matching values, with top counts a₁≤p−1 and b₁≤q−1. The dot product is at most (q−1)a₁+a₂≤(p−1)(q−1)+1, using rearrangement and concentrating the capacity of the second list into its top two entries. If only one parameter list varies, the relation consists of whole p-columns or whole q-rows. In particular any nonzero difference has at least p sites.

### p≥17

Choose a shortest representation u, of length m. Any different vector has size at least max(m,p−m)≥ceil(p/2). In each corresponding row the sites are R-spaced, so they cost at least R f(ceil(p/2)). Since f(ceil(p/2))≥9p/8 for p≥17, take α=9/8, with u the only cheap vector. The possible loss is at most 2α, and α(R−2)>R as R≥23.

### p=5,7,11,13

Set the cheap cutoff K to 4,5,6,7 respectively. Two different cheap vectors differ in ℓ¹ norm at most 2K. By the kernel description and 2K<min(2p,p+q−2), their difference is one p-column or q-row with coefficient ±1. There cannot be three mutually different cheap vectors: two singleton signed cycles from the same reference either agree, differ by two cycles or by twice a cycle, or involve both varying parameter lists. None of the latter differences is a single signed cycle. If two cheap vectors occur their sizes sum to at least p.

Other rows cost ≥R f(K+1), with f(K+1)=6,9,12,16 respectively. For p=7,11,13 take α=R/(R−2)+1/100, which is below both 2 and R f(K+1)/(pq). If there are two cheap vectors both have size at least p−K≥2, so together they lose at most 2α; the one-vector loss is also at most 2α. Again α(R−2)>R.

For p=5 at most one of the two cheap vectors can have size one, so the loss is at most 4α−2. Use α=6/5 for R≥17, α=5/4 for R=13, and α=4/3 for R=11. Each is below the available ratio 6R/(5q) and gives αR−(4α−2)>R.

### p=3, q≥7

Use K=3 and the other rows cost ≥4R. Any two cheap vectors differ only by whole 3-columns: their norm distance is at most six, below q and the mixed support threshold. Within this class, normalize each column by subtracting its integer median. This uniquely minimizes the total size m. If m=1, the only alternative up to size three is the size-two complementary column. If m=2, the extra cost is at most one: there are at most two possible unit shifts (one each in two occupied columns, or up to two directions in a single occupied column). They give size-three alternatives. A zero column costs three to shift, and a shift by two costs at least two. If m=3 there is no alternative. The possible cheap list is therefore bounded by [1,2] or [2,3,3], allowing sublists. Loss is at most max(4α−2,3α). For R≥13 use α=4/3; for R=11 use α=3/2. Both are below 4R/(3q) and give cost strictly above budget.

### p=3, q=5

The same K=3 enumeration has 3,900 nonzero readings. The possible lists of counts of vectors of sizes 1,2,3 are (1,1,0), (0,1,1), (0,0,1), (0,1,2), (0,0,2), (0,1,3). For R≥11 take α=2 below 4R/15; the loss is at most eight for any list. At R=7 only, use the literal phase distances. Translate an integer median of the support to zero; this preserves a nonzero common reading, up to a common rotation and a relabeling of residues. For each of the seven residues and each reading, take the minimum of 28 (the four-term lower bound) and the exact distance charge of any of its short vectors, using the nearest required sites mod 105. Sum across residues. The minimum over all 3,900 readings is **142>105**; if no short representation exists the lower bound is 196. Thus not even the nonzero mixed block fits. No partition census is needed.

## Exact replay of the 15-root lists and the 105 distance bound (Node.js)

```js
const P=15,Q=7,N=P*Q,store=new Map(), phi=[1,-1,0,1,-1,1,0,-1,1];
const B=Array.from({length:P},(_,s)=>{
 const a=Array(P).fill(0);a[s]=1;for(let i=P-1;i>=8;i--)if(a[i]){
  const t=a[i];for(let j=0;j<=8;j++)a[i-8+j]-=t*phi[j];
 }return a.slice(0,8);
});
const reach=Array.from({length:Q},()=>Array(P));
for(let r=0;r<Q;r++)for(let j=0;j<P;j++){
 let x=0;while(x%Q!==r||x%P!==j)x++;
 reach[r][j]=[x-N,x,x+N,x-2*N,x+2*N].map(Math.abs).sort((a,b)=>a-b).slice(0,3);
}
const rec=(i,last,V,ids)=>{
 if(ids.length&&V.some(Boolean)){
  const k=V.join(), R=store.get(k)??[];R.push(ids);store.set(k,R);
 }
 if(ids.length===3)return;
 for(let j=i;j<P;j++)for(const sg of [-1,1])if(j!==i||last===0||last===sg)
  rec(j,sg,V.map((x,w)=>x+sg*B[j][w]),[...ids,j]);
};
rec(0,0,Array(8).fill(0),[]);
const hist={}, hit=[];
let min=Infinity;
for(const [A,R] of store){
 const x=reach.map(row=>Math.min(28,...R.map(S=>S.reduce((s,j,i)=>s+row[j][S.slice(0,i).filter(k=>k===j).length],0))));
 const cost=x.reduce((x,y)=>x+y,0);
 if(cost<=105)hit.push([A,R,x,cost]);
 min=Math.min(min,cost);hist[cost]=(hist[cost]||0)+1;
}
if(store.size!==3900||min!==142||hit.length)throw Error("certificate");
console.log(store.size,min,hist);
```

## Archive draws

- [Tournament gauge and tie paths](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/05-knowledge/hypotheses/HYP-1940-tournament-analysis-gauge-functor.md) suggested normalizing whole columns by an explicit gauge before counting inequivalent short representations.
- [The tournament affine cyclotomic compiler](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/05-knowledge/results/session43_observers_phase_guards_20261023/cyclotomic-lattice/NOTE.md) suggested retaining the integer kernel, not just its complex evaluation.
- [The Lonely Runner scale-three triple owner](https://github.com/eliottcassidy2000/math/blob/8aae0a2a0a1b471ba09d3439d2975d43965f542c/07-reflections/lrc14-scale-three-triple-owner-haar-root-20260903.md) suggested separating short competing three-owner profiles before applying a single bulk cost.

These guide the method. There is no claim of a reduction between the underlying conjectures.
