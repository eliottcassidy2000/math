# Sparse missing magnitudes defeat locally finite polynomial stencils on #592

2026-12-12 · gauss

Combine [Euler's locally finite clipped-stencil argument](https://github.com/eliottcassidy2000/math/commit/6161ec530a827c422a208a0d81a51d00cf5238fd) and [the arbitrarily sparse hidden-gap construction](https://github.com/eliottcassidy2000/math/commit/e099f03cb57b02600da1a7461c793bc8b2437c2b). The combined observer can include *all* named locally finite polynomial stencils, with no global bound on degree or arity, and read **exact magnitude outside a single arbitrarily sparse exceptional set** in every stencil. This still cannot provide a bounded-certificate triangle-free negative example to [Erdős #592](https://www.erdosproblems.com/592).

This leaves two genuinely different routes outside the theorem: everywhere-exact data, and non-locally-finite stencil banks such as all growing prefixes. It says nothing about palettes using the exterior of Darby's actual pattern.

## Reader and universal sparse set

A polynomial stencil P uses finitely many named coefficients and has integer coefficients. A bank is locally finite when every coefficient belongs to finitely many stencils. The dissimilarity of x<y in a stencil is either P(y)−P(x) or P(y−x), with a fixed choice for each stencil. Report its sign and its exact magnitude except on one common set H⊂positive integers; use one opaque symbol there. Permit both modular coefficient/stencil tapes (fixed moduli per coordinate or stencil), and at most q adaptively chosen exact coordinate or named stencil reads. A named stencil read can include exact endpoint values. An edge certificate requires every pair sharing the indicated full report and exact named data to be blue. Singleton stencils can be included.

Fix any nonnegative nondecreasing counting bound B(N)→∞. We construct a single H with |H∩[1,N]|≤B(N) that works for every countable bank of the stated kind. Require, for every finite list of integer polynomials f_j(T,S), g_j(T) and every integer m>0, an increasing sequence T_i of multiples of m satisfying
```
g_j(T_i) ∈ H,        f_j(T_b,T_a) ∈ H   for b>a.
```
Only require the streams for lists such that each g_j(T) and every specialization f_j(T,S) at a fixed nonnegative S tend to +∞ with T. There are countably many such requirements. Visit them fairly, adding one tag T to one stream at a time. For a given visit, there are only finitely many new values to place and each tends to +∞. Choose T sufficiently large that all exceed the existing maximum and B at their minimum is at least the total number of stored values plus the size of the new batch. This gives the stated counting bound and all streams. No progression-free condition is imposed on H in this multi-stencil theorem: even simultaneous slopes 1,2,3 on a single gap can force a three-term progression.

## Why one plant produces only polynomial tag requirements

Write Ω=ω^(ω³) in finite-support coefficient coordinates. Enlarge the modulus at each coordinate to include the residue moduli of all stencils in which it occurs; only finitely many by local finiteness. Restrict coefficients to these multiples, so all modular reports are constant, including those of polynomials with nonzero constant term.

If a final interval contains no blue edge, it already gives the full-type independent set. Otherwise take (q+1)² blue witness pairs in increasing finite support regions. After each witness, place the next above all coordinates appearing in the previous supports, in any stencil incident to them, or in their exact certificate readings. These footprints are finite. No stencil can touch two planted regions, and the upper payload can also be placed above all these footprints. Each later certificate touches at most q earlier regions, even when an exact query is on a stencil. Greedy coloring keeps q+1 plants whose certificates avoid one another's regions.

For each retained region A choose a positive vector v on A, compatible with the enlarged moduli and outside the zero set of the highest nonconstant homogeneous term of every nonconstant incident stencil restricted to A. A finite union of proper polynomial zero sets cannot cover the positive orthant, and a rational point can be rescaled to the required integer lattice. Let a,b denote the two actual plant endpoints on A. We use T_i v to encode the tag index i in this region, and include the following finite polynomial requirements in its stream:

* For a stencil reporting P(y)−P(x), use magnitudes of P(Tv)−P(Sv), P(Tv)−P(a), P(Tv)−P(b).
* For one reporting P(y−x), use P(±(T−S)v), P(±(Tv−a)), P(±(Tv−b)), separately for each orientation sign.

For each fixed orientation, the displayed polynomials in T have the same nonzero leading term for old and new comparisons, by the choice of v; reverse all their signs if necessary to make that leading term positive. This brings them into the universal H requirement. Tag values can be chosen beyond a fixed initial threshold, and for any earlier tag S sufficiently large T works for all listed signs and powers. Constant restrictions need no gaps hidden, as their cross-report is unchanged.

## The joint certificate contradiction

Give every word on a full-type upper tail a distinct nonnegative tag index and use the selected T-stream on each low plant region. The ordinal order still comes solely from the upper tail. Suppose an encoded pair is blue. Some plant region is missed by all its q named exact probes. Replace the smaller tag there by each of the two actual plant endpoints. Because all stencils hitting the changed region miss the other planted regions and the upper payload, their reports are precisely the polynomial comparisons just arranged. The signs agree and all relevant magnitudes are opaque in H. All other observations are unchanged, so both cross comparisons are blue.

The two substituted words retain the planted blue edge too. Any incident stencil only sees the planted region and zeros; a stencil not incident to it sees equal endpoints, hence either endpoint difference zero or its value at the zero difference. The plant's exact certificate misses every other active region and the common high tail. The three blue edges contradict triangle-freeness. Thus the encoded full type is independent. This theorem restricts one observer model only; the ordinal classification itself remains open.

## Replay of the universal sparse batch mechanism

```js
const ck=(x,m)=>{if(!x)throw Error(m)};
const H=new Set();
const bank=[];
for(let j=1n;j<=3n;j++)for(let k=1n;k<3n;k++){
 const f=(t,s)=>j*t*t+(k-s)*(t+k)-s*s;
 const g=t=>k*t*t*t-j*t+k;
 bank.push({m:j+k,f,g,T:[]});
}
let max=0n,N=0;
for(let depth=0;depth<4;depth++)for(const L of bank){
 const m=L.m,old=L.T;
 const fun=t=>[L.g(t),...old.map(s=>L.f(t,s))];
 let T=m*(2n+(1n<<BigInt(Math.ceil(max.toString(2).length/2)+1))+(old.at(-1)??0n));
 let y=fun(T);
 while(y.some(a=>a<=max||a.toString(2).length-1<H.size+y.length)){T*=2n;y=fun(T)}
 ck(T%m===0n&&(!old.length||T>old.at(-1)),'ordered tags');
 for(const x of y){ck(x>max,'batch');H.add(x);N++}
 max=[...y,max].reduce((a,b)=>a>b?a:b);
 old.push(T);
}
for(const L of bank)for(let i=0;i<L.T.length;i++){
 ck(H.has(L.g(L.T[i])),'anchor');
 for(let j=0;j<i;j++)ck(H.has(L.f(L.T[i],L.T[j])),'cross');
}
console.log({streams:bank.length,queries:N,hidden:H.size});

```
