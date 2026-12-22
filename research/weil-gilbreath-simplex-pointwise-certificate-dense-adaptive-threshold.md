# Pointwise span certificates and the exact dense adaptive threshold

The [fixed bank cut theorem](https://github.com/eliottcassidy2000/math/blob/52f7a4506e887b3dc394217d0703c04c8e2bf64c/research/weil-gilbreath-simplex-contiguous-span-fixed-budget-cut-law.md) and [Euler's positivity graph](https://github.com/eliottcassidy2000/math/blob/6a5aa0580797204bdaca72afde8f22fecf26bc80/research/gilbreath-overlap-positive-gap-shortest-path-ambiguity.md) lead to a pointwise certificate law for cyclic interval observations on the full integer simplex w>=0, sum w=C. There are K named boundary positions and a known total; all spans reduce to single cyclic intervals or their complements.

For a fixed tape w with s=|support w|, its exact noiseless certificate cost (choose the bank knowing w, but require uniqueness among all simplex inputs) is

    cert(w) = min(s,K-1).

For adaptive worst-case full recovery, in general

    T(K,C) >= min(C+1,K-1)      (K>=2, C>=1).

In particular for every K>=3 and C>=K-2, the exact worst-case adaptive cost is K-1, even though individual inputs can have far smaller certificates. This complements [Hardy's separated-arc lower bound and paired-ternary upper](https://github.com/eliottcassidy2000/math/blob/c26eaff80ffbbbaf3823064e1249d32c302ad421/research/hardy-gilbreath-multiunit-adaptive-paired-ternary-bound.md) in a dense regime where the sparse entropy bound is weak. No actual-prime feasibility assumption is made.

## 1. Directed certificate cut and optimum for a specified tape

Let G be a query graph on the K cyclic boundaries. Subtract w from another tape w', and write the difference as H_(i+1)-H_i for an integer potential on the cycle. For every zero site w_i=0, positivity imposes H_(i+1)>=H_i. Thus after contracting every connected component of G, retain a directed edge i->i+1 for each zero site (on its contracted images). The transcript of w is unique iff this directed zero-edge quotient is strongly connected.

The forward implication follows from nondecreasing potential on directed edges: strong connectivity forces constant potential. For the converse if it is not strongly connected, choose a sink-component shore S in its condensation (or a nonempty proper terminal union) and use H=1_S. No directed zero edge descends, so w'=w+ΔH is nonnegative: negative steps are -1 only at positive sites. It has the same sum, same replies, and differs from w.

More quantitatively the exact distance from the reply word of w to a reply word of any distinct other input is

    min_(nonempty proper S: zero edges never leave S) |delta_G(S)|

where S is a subset of original boundary vertices, before contraction. The proof is by level sets of the actual integer H; every level set is closed under the zero edges. Its query cut is contained in changed replies. Conversely the indicator witness realizes each such cut with a valid tape. This is a pointwise, not uniform, error/erasure criterion.

For the clean lower bound let b be the number of query components. If b>=2 each needs at least one outgoing zero edge, hence b<=K-s. A bank needs >=K-b>=s queries. If b=1 it needs K-1. These lower bounds give min(s,K-1). For upper bound read each positive singleton coordinate, at cost s: since these already sum to C, every remaining gap must be zero. If s=K, read any K-1 coordinates since the total is known. For C=0 no reads are needed.

Uniformly over the weak compositions of C>0, the expected certificate cost is exactly

    KC/(K+C-1) - binom(C-1,K-1)/binom(C+K-1,K-1),

with the last term zero when C<K. This follows by stars and bars: the marginal probability of positivity is C/(K+C-1); only the all-positive case saves one from s. This is the expectation of best instance-specific certificates, not the expected cost of an unknown-input algorithm.

## 2. First-read adversary and dense adaptive exactness

For 1<=C<=K-2 take an algorithm's first nontrivial query, whose two endpoints are u,v. Choose the actual input w to have exactly C ones and K-C zeros, with both u and v zero coordinates. Such a choice is possible, and the adversary may select it once the first query is known, prior to replying. Follow the true transcript of this w.

Suppose the algorithm terminates in at most C queries. The number b of query components then satisfies b>=K-C, the number of zero edges. If b is larger than that, uniqueness is impossible by the pointwise certificate bound. At equality, the zero-edge quotient would have to be a strongly connected digraph with b vertices and exactly b directed edges. It must be one directed cycle (each vertex has outdegree one, and there are no loops). But the first query joins the two zero-edge tails u,v, putting at least two outgoing zero edges in one component. This contradicts the cycle condition. Thus every algorithm has a C+1 worst-case transcript. For C>=K-1 choose an input with at least K-1 positive sites to force K-1 reads by the pointwise bound. The ordinary K-1 coordinate bank recovers any tape, proving the dense equality.

More precisely, on any unique transcript with b>=2 the number of query components containing distinct zero-edge tails must be b. Every merged pair of zero tails reduces this count and consumes additional queries compared with the pointwise best. Under a uniform weak-composition prior, any deterministic or randomized choice of nontrivial first query has probability

    binom(C+K-3,K-3)/binom(C+K-1,K-1)    (K>=3)

of hitting two zero-coordinate tails. On that event the transcript must use at least cert(w)+1 reads, by the same argument with s in place of C. Thus expected adaptive cost is at least the average certificate formula plus this explicit probability. It is not claimed sharp.

As a physical check on the certificate/worst-case distinction, the [actual full ten-state tetrahedral mass-two prime fibers](https://github.com/eliottcassidy2000/math/blob/1ad8732369c7c4bc63eaf0bd53638728cfda41e9/research/weil-gilbreath-full-ten-state-prime-simplex-apex-budget-separation.md) have four doubled vertices certified by one coordinate and six mixed vertices certified by two. Yet recovering the entire occupancy in the full simplex of ten words requires three adaptive reads. The first of those prime families has an easier apex quotient requiring only two reads, so even the exact full-tape lower bound must not be silently applied to the apex alone.

## Finite replay

Enumerated all simple interval banks on K=2,...,6 and all nonempty supports, testing the zero-closed-cut criterion rather than relying on a numerical optimization. Expected 119 support checks:

```js
let checks=0;for(let K=2;K<=6;K++){
 let E=[];for(let i=0;i<K;i++)for(let j=i+1;j<K;j++)E.push([i,j]);let cuts=[];
 for(let S=1;S<(1<<K)-1;S++){
  let neg=0;for(let i=0;i<K;i++)if((S>>i&1)&&!(S>>((i+1)%K)&1))neg|=1<<i;
  let Q=0;for(let j=0;j<E.length;j++)if((S>>E[j][0]&1)!=(S>>E[j][1]&1))Q|=1<<j;cuts.push([neg,Q]);
 }
 for(let supp=1;supp<1<<K;supp++){
  let best=99,eligible=cuts.filter(([neg])=>(neg&supp)==neg);
  for(let B=0;B<1<<E.length;B++){let n=0;for(let x=B;x;x&=x-1)n++;if(n>=best)continue;if(eligible.every(([_,q])=>B&q))best=n}
  let s=supp.toString(2).replace(/0/g,"").length;if(best!==Math.min(s,K-1))throw Error([K,supp,best]);checks++;
 }
}
if(checks!==119)throw Error(checks);
```

Three archive mechanisms:
- [Source-triangle zero certificate](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/research/tournament_parity_source_triangle_certificate_20261214.md): a zero read becomes an inequality and reachability forces all implied inequalities. Here the named zero sites are directed potential inequalities.
- [Sparse valuation orbit certificate](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/shannon_valuation_sparse_orbit_certificate_20261212.md): a sparse stopping certificate need not make its greedy policy optimal; likewise the known-input support read is not the unknown-input adaptive optimum.
- [Mixed scalar relative rank and adaptive pair crossing, THM-2274](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/01-canon/theorems/THM-2274-mixed-scalar-relative-rank-harvest-and-adaptive-pair-crossing.md): choose the relevant pair after the marked cut is named rather than treating all pairs as independent. Here the adversary's choice of the first query's two zero tails is the concrete crossing obstruction.

The sparse/dense sharp adaptive interpolation for intermediate C remains open; no bound on actual prime gaps or proof of Gilbreath follows.
