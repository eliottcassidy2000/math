# A common phase rounding realizes graph coloring and Max q-cut

2026-12-12. The [graphic carrier model](https://github.com/eliottcassidy2000/math/commit/c6b9b81d5fd72f1fd7f9740a3321c217f99151ed) imposes one required phase offset on each graph edge, turning simultaneous alignment into a gain-forest problem. The [arbitrary-arity cycle construction](https://github.com/eliottcassidy2000/math/commit/93ce860a9fe71c0b5de6da953839f31cfcdf9371) hides the first defect until the full cycle. Here a different use of the phase options realizes **all q-colorings of an arbitrary graph** and exactly selects a maximum q-cut at small coupling. A single rounding origin decodes a coloring even from completely arbitrary physical phases, not just from phases close to the designated discrete color placements.

## Statement

Let H be any simple graph on k>=2 vertices and fix q>=2. Choose sufficiently small gamma>0 as specified below. There are k antiperiodic sign templates with polylogarithmically many jumps for which all pairwise optimal normalized correlations tend to gamma. For every coloring f:V(H)→{0,...,q−1}, the aligned Gram tends to

    G_f = I + gamma ( A(K_k) − A(H_mono(f)) ),

where H_mono(f) consists of the graph edges whose endpoints receive the same color. Conversely every phase tuple has a coloring f for which its actual Gram is bounded **entrywise** by G_f+o(1), uniformly over phase tuples. The limit phases for a coloring are explicit. Thus all pair maxima can be glued simultaneously exactly when H is q-colorable.

At the central coupon radius and common strong bias b>1/sqrt(2), with theta the one-root exponent, the exact joint price is

    theta · min_f 1^T G_f^(-1) 1.

If gamma<=1/(100 k³), any minimizing coloring is a **maximum q-cut** of H: it maximizes the number of graph edges between distinct colors. The exact price still distinguishes arrangements within that optimal cut size. This is an asymptotic physical coupon law with k,q fixed as the word length tends to infinity, not a statement about the zero-miss probability of a common finite bank.

## Private windows on a common color grid

Set delta=1/(10q). For each unordered pair i<j introduce matched window types (i,j,r) with r ranging over the integers from −(q−1) to q−1. Omit r=0 exactly for the edges of H. Let M be the number of types and enumerate them by h=1,...,M. In the templates of i and j put intervals of common length gamma at

    u_h = 1/4 + h delta/(10M),       u_h+r delta,

respectively. Take gamma<=min(delta/(100M),1/(100k³)). All intervals of a row are disjoint: distinct r shifts are separated at scale delta, and starts within one shift slot have spacing delta/(10M). They stay in the interior of [0,1). Their labels are unique except for the intended two copies.

Inside the two copies of one window place the same square wave in the local interval coordinate. Give each window type its own frequency, and give each template's unused part its own private background frequency. Take all these positive integer frequencies tending to infinity with ratios of successive frequencies tending to infinity (e.g. successively higher fixed powers of log m), then extend the filled templates antiperiodically and sample on m sites. For different labels, the overlap is uniformly o(1): partition the overlaps into the finitely many interval pieces and the slower wave's sign intervals. On each, the faster oscillation integrates to O(1/p_fast); there are O(p_slow+1) pieces. Sampling adds O(p_max/m) for jump errors. A matched piece contributes at most gamma in absolute value, and can overlap only if the two phase offsets differ by r delta to within gamma **modulo one**. At most one such r can overlap for any pair, since gamma is much smaller than delta. We use modulo one for this necessity, so an off-grid alignment near an antipodal displacement cannot invalidate the argument by flipping its wave's sign.

For a specified coloring, take phases s_i=f(i) delta in the convention T^s c(t)=c(t+s). Then exactly the matched type with r=f(j)−f(i) overlaps on its full window if it exists, with identical local phase, same sign, and no wrap in that window. If the pair is a monochromatic edge there is no such type and the overlap is o(1). This gives G_f. For each single pair, two distinct colors already attain gamma.

## Rounding any tuple, not only designed placements

Fix any physical phases s_i and let U be uniform in [0,delta). Set

    B_i = floor((s_i+U)/delta),       f(i)=B_i mod q.

Consider any pair with a matching window overlap. For its unique type r, write s_j−s_i = r delta+e modulo one, |e|<gamma. Modulo 1/delta=10q, the rounded difference B_j−B_i equals r except on a set of U of relative length at most |e|/delta. Indeed it compares two floor functions with a common fractional origin and a displacement of less than one grid step. A union bound over all pairs costs at most binomial(k,2) gamma/delta <1, so some single U preserves **every** matching pair simultaneously. A wrapping change by one in physical phase adds 10q grid indices and does not change the color reading.

If an edge of H has any matching overlap then r is nonzero with |r|<q, and its endpoints receive different colors. Therefore a monochromatic edge of the rounded coloring has no matched overlap at all, while all other pair correlations are at most gamma+o(1). This proves the entrywise bound. Sign cancellations inside matching windows only make that bound easier to satisfy.

## From entrywise dominance to the physical price

All G_f are positive definite at these small couplings. If x=G_f^(-1)1, the infinity norm Neumann estimate for gamma A gives ||x−1||_infty<1, hence x>0. Since G_f has nonnegative off-diagonals and G_f x=1, also x<=1 coordinatewise.

For the strong-bias phase-Gram functional, any probe x in [0,1]^k gives normalized lower bound

    price(G)/theta >= 2∑x_i − x^T G x,

by the supporting line at the common residual kink. If G is entrywise below G_f+o(1), plugging in the nonnegative x above gives at least 1^T G_f^(-1)1−o(1). At the constructed coloring phases, the same x supplies a tilt reaching the kink on every carrier and gives equality. Minimizing therefore gives the claimed physical price by the [joint phase-Gram law](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154); the templates meet its slow-jump assumption.

Expanding the resolvent at gamma=0 gives k−2 gamma times the number of retained pairs, with remainder at most k(gamma(k−1))²/[1−gamma(k−1)] < gamma/50 under the displayed bound. A gain of one retained pair therefore strictly beats any change in the remainder. Maximizing retained pairs is exactly Max q-cut, since nonedges of H are always retained. This also separates the complete equal-overlap price from every non-q-colorable case, without a cycle criterion.

## Exact arbitrary-order specialization

Take H=K_k and q=k−1, k>=3. Every proper sublist admits all pair maxima, but the full list must miss a pair. Coloring with exactly one duplicate attains the Gram with all off-diagonals gamma except one zero; every full phase tuple is dominated by a permutation of that matrix, since it misses at least one pair. Write r=k−2. The two missing-edge endpoints get probe x=(1−gamma)/D, each other carrier gets z=(1−2gamma)/D, where

    D = 1+(k−3)gamma−2(k−2)gamma².

The normalized full price is (k−2(k−1)gamma)/D, and the all-compatible comparison (e.g. H empty) has price k/[1+(k−1)gamma]. Their exact difference is 2 gamma(1−gamma)/(D[1+(k−1)gamma]). This recovers arbitrary first obstruction order by pigeonhole rather than by a single inconsistent cycle, and the general graph version retains the cut objective rather than just whether a cycle closes.

Archive connections:
- [Prime-budget hypergraph cover](https://github.com/eliottcassidy2000/math/commit/19cf48c190ae26a07f105d2791e80cc03b8ae973): a private arithmetic label per incidence lets a combinatorial optimization survive in a physical rate. Here the labels are matched frequency windows, not primes.
- [Exact common rounding of the Collatz phase envelopes](https://github.com/eliottcassidy2000/math/commit/9cc6a6700ed1975bacadbff2934e8eaafd46a593): one rounding offset can preserve a whole family of marked comparisons. In this construction its existence follows from a union bound rather than the Bellman envelopes.
- [Two detuned Lonely Runner phases](https://github.com/eliottcassidy2000/math/commit/fb1d4ce6aba7f88debb27caf532a18ab8b96b111): quantify how many bad rounding offsets a nearly aligned pair can forbid before summing those costs across the bank.

The replay sanity-checks common rounding for 4,080 finite phase fixtures and the exact complete-graph probe algebra for eight orders. The realization and decoding proofs above do not rely on these fixtures.

```js
function checkColorPhase(){
  let cases=0, rounds=0;
  for(let k=3;k<=10;++k){
    const r=k-2,n=1000, g=1;
    const den=n*n+(r-1)*g*n-2*r*g*g;
    const u=n*(n-g),v=n*(n-2*g);
    if(n*u+r*g*v!==n*den || 2*g*u+(n+(r-1)*g)*v!==n*den)throw Error("closed probe");
    if((2*u+r*v)*(n+(k-1)*g)-k*n*den!==2*n*g*(n-g))throw Error("gap");
    for(let q=2;q<=Math.min(6,k);++q){
      const D=1000, M=10*q*D, mod=(x,m)=>(x%m+m)%m;
      for(let seed=0;seed<120;++seed){
        const s=Array.from({length:k},(_,i)=>mod(((i+seed)%q)*D+((i+1)*(seed+17)%7)-3,M));
        const A=[];
        for(let i=0;i<k;++i)for(let j=i+1;j<k;++j){
          const d=mod(s[j]-s[i],M);
          for(let t=-(q-1);t<=q-1;++t) if(Math.abs(mod(d-t*D+M/2,M)-M/2)<=4) A.push([i,j,t]);
        }
        let found=false;
        for(let h=0;h<D;++h){
          const b=s.map(p=>Math.floor((p+h)/D));
          if(A.every(([i,j,t])=>mod(b[j]-b[i]-t,q)===0)){found=true;break;}
        }
        if(!found)throw Error("common rounding");++rounds;
      }
    }
    ++cases;
  }
  return {cases,rounds};
}
console.log(checkColorPhase());
```
