# Ye–Zhang's polynomial factorization: weighted resultant budgets and missing pivots

Source: Xuda Ye and Zhihan Zhang, [Factoring Integer Polynomials by Random Projections](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/main.tex), reading the pinned LaTeX manuscript and its algorithm files. It factors **dense polynomials in Z[X]**, not integer inputs into primes. Its signed integer content is returned as one scalar. This note does not extrapolate the method to integer factoring, cryptographic problems, or a solution of Gilbreath or the absolute-shtuka program.

## Section-by-section mechanism audit

| Source | What does the work | What would break the transfer |
|---|---|---|
| [1. Introduction](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/01-introduction.tex) | The finest certified partition of the mod-p factors gives the rational irreducible factors. Randomness changes search cost, not acceptance. The parameters are degree d, coefficient height H, and r good-prime pieces. | r depends on p even with a single rational factor. Factorizations modulo different primes do not come with canonical matched columns. |
| [2. Local factors and certification](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/02-local.tex) | Strip signed content; keep squarefree support and multiplicities. Degree and squarefreeness give compatible monic lifts. A degree-m_i local congruence to precision P_i contributes m_i log P_i to the resultant ledger. Equal-column candidate classes are lifted, checked at the original good prime, and verified by exact multiplication. The coefficient/one-norm gate controls the cost even on rejected candidates. | Exact product alone would allow returning the whole input. The proof needs the retained true block-indicator span, so a candidate class cannot join distinct rational blocks. |
| [3. Projection](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/03-projection.tex) | The polynomial D_i is the denominator-cleared logarithmic derivative of a local factor; in its own component it equals f', and in the others it is zero. The common functional can be pushed down a product tree by transpose multiplication. Rounding is designed to keep every true block sum near an integer. Digit chains tame input entry length before short-row extraction. The concentration lemma is applied before seeing the extracted rows to a prescribed finite box; a resultant turns local matches into global rank control. | Checking an adaptive row against a pointwise probability claim after choosing it from the same draw would not prove separation. Squarefree reduction is essential for f' to be a unit in the local components. |
| [4. One projection](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/04-single.tex) | Lift once to a common high precision, draw a column, extract short rows, and certify. Differences within each block and the rank bound show separation outside a small exceptional event; good preparations are reused across retries. | This is not one deterministic projection that works for every input, or exact recovery merely from small real distances. |
| [5. Pivots](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/05-pivots.tex) | If h is the current dimension and t is the number of true blocks, at most 2(h−t) pivots belong to multiply-pivoted blocks. Normalized isolated rows can be tested by inexpensive divisibility screens. Marking costs at most 4(h−t) pivots. Assign a target value to m_i log P_i, not a uniform local exponent, to cap the total work per stage. | Never silently treat an unmeasured pivot as fixed. The last section below measures exactly the kernel this would leave. |
| [6. Finite grids](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/06-grid.tex) | Find many auxiliary primes with a suitable large divisor of q−1 via an averaged progression count and collision bound. Split low and high degrees by a shift and coordinate inversion. Parameter curves and Hasse evaluations on product grids implement evaluation and its transpose. | The special-prime supply is averaged over flexible divisor ranges; it is not a theorem about any prescribed set of prime values, let alone consecutive primes. |
| [7. Unequal arithmetic](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/07-batch.tex) | Radix-decompose exponents into several variables; evaluate in auxiliary rings and reconstruct with CRT using proven coefficient bounds. Transpose only after putting the contributions in a common frame, then round in two steps rather than forming a giant joint denominator. Active factors leave the lift when their own target is reached. | Componentwise precision does not mean one can omit rounding error or reconstruct without a height envelope. |
| [8. Two projections](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/08-double.tex) | Keep the first column across the trial. Resample the second on named selected components, subtract the local derivative contribution, and intersect the binary space with the new short-row space. Correct block indicators survive every draw. On a good stage the excess dimension drops, and the final **exact** test is the only acceptance gate. | Randomness supplies progress, not a chance of false acceptance. A first-column failure is counted once, while fresh stage choices are charged conditionally. |
| [9. Experiments](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/09-experiments.tex) | Prism uses a variant of the single-projection idea and some inputs terminate before projection. Reported medians and tails compare implementations on generated inputs under fixed conditions. | These measurements do not test the theoretical second projection or the recursive reducer, and do not verify the asymptotic bound. |
| [Appendix A](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/a-comparison.tex) | Gives a deterministic degree-by-degree baseline and compares classical LLL on the same digit basis. The two-column height improvement does not require the paper's faster reducer. | A shared degree exponent under fast multiplication is not evidence of identical behavior in height. |
| [Appendix B](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/b-matrix.tex) | Packs shaped Laurent products, balances the three matrix roles in a tensor construction, then recovers the desired coefficient with a single interpolation parameter shared by the tensor copies. | Keeping the desired middle indices is essential. This is a marked contraction, not an identity on unmarked tournament isomorphism classes. |
| [Appendix C](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/c-reduction.tex) | The [schedule](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/c-schedule.tex) tracks Gram–Schmidt prefix potential across fixed cuts; the [precision proof](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/c-precision.tex) propagates multiplicative Gram inequalities through the same integer actions and projected subintervals; the [cost proof](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/appendices/c-cost.tex) charges transferred precision to the cuts that moved. | An approximately good basis cannot replace exact lattice membership; keep the actual unimodular row actions. |

The source's proved bit bounds, with polylogarithmic factors suppressed, are d⁴+d²H for its plain one-column routine and d^(13/4+o(1))+d^(1+o(1))H for its fast two-column routine. At the same multiplication choice, the second projection principally saves the coefficient-height term. This is the authors' stated result, not a rerun of their benchmarks. The distinct factors, their multiplicities and one signed content determine the polynomial; the paper's Ω(dH) worst-case output argument measures that bit cost, not elapsed-time comparisons.

## New extension A: keep the profile, not just the least precision

Use the hypotheses and notation of the [resultant rank proposition](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/704a4eb26c82cb843e3ff279dbfd8180af9720c2/Paper/sections/03-projection.tex) but permit different weights \(w_i=m_i\log_2P_i\). In a genuine factor block \(C\), let \(k_C\) be the rational rank of its measured column differences from a reference. Sort its measured weights \(w_{C,1}\ge w_{C,2}\ge \cdots\). The proof yields the stronger certificate
\[
 \sum_C \sum_{a=1}^{\lceil k_C/2\rceil} w_{C,a}
     \le 1024 n(D_p+Lj).
\]
Indeed the paper's bounded pigeonhole combination makes **any specified** floor((k_C+1)/2) coordinates zero without annihilating the entire block. Specify the heaviest coordinates. The same nonzero resultant therefore pays their full sum, not that number times the global least precision. The same upper bound, including the sum of coefficient logs over all irreducible factors, is unchanged. This also yields per-block inequalities before summing (retain that block's Sylvester bound). The original uniform-Q statement follows by bounding this sum below by \((Q/2)\sum_C k_C\).

A more flexible ledger exposes why one cannot request arbitrary zero coordinates for free. With \(l=k_C+1\) independent rows, coordinate entries bounded by \(A\), and \(1\le u<l\) zeros requested, let \(B=\lceil(3lA)^{u/(l-u)}\rceil\). Two coefficient choices in \(\{0,\ldots,B\}^l\) coincide on those coordinates: there are at most \((2lAB+1)^u\le(3lAB)^u\le B^l<(B+1)^l\) possible images. Their difference leaves some block coordinate nonzero by independence. If \(lAB<P\), its common local class is nonzero exactly as in the source; for each row-polynomial norm at most \(H_0\), the combined polynomial norm is at most \(lBH_0\). Thus the sum of the chosen \(u\) weights is bounded by the corresponding Sylvester log bound with \(lBH_0\). This gives a menu trading more certified zeros against coefficient height and common precision. Near \(u=l\) the height increases sharply, and without the strict common-modulus inequality this proof does not work.

## New extension B: count precisely what partial pivot sampling leaves invisible

Let \(\mathcal P\) be the pivots of the current binary space \(V\supset W_2\) and \(I\subseteq\mathcal P\) a subset measured in a stage. For each true block \(C\), put \(j_C=|\mathcal P\cap C|\ge1\) and \(u_C=|I\cap C|\). Measured within-block differences define the linear map \(\partial_I\) on \(V\). Then
\[
 \dim\ker(\partial_I|_V)-\dim W_2
  =\Delta(I):=\sum_C\bigl(j_C-1-\max(0,u_C-1)\bigr).
\]
Pivot coordinates freely identify \(V\) with an ordinary binary coordinate space. Inside a block the \(u_C\) selected coordinates contribute exactly max(0,u_C−1) independent equalities, and different blocks use disjoint coordinates. The true block space supplies one dimension in the kernel per block. This proves equality, not just a union bound.

For the resulting intersection \(V'\), the kernel could shrink but it still contains \(W_2\). Lift nonzero binary minors to integer minors **before** using rational rescaling of the integer rows; as in the source, an even rescaling could destroy the binary rank. Combining rank-nullity with A gives
\[
 \dim V'-\dim W_2 \le \Delta(I)+
 \max\left\{\sum_C k_C:\
 \sum_C\sum_{a\le\lceil k_C/2\rceil}w_{C,a}\le1024n(D_p+Lj),\
 0\le k_C\le\max(0,u_C-1)\right\}.
\]
This maximization is a finite cost-by-rank dynamic program; use exact rational lower bounds for the weights if numerical representation is an issue. In a toy profile with weights (140,20,3,1), (95,10,2), (90,5), and a total resultant budget of 200, it certifies at most 3 measured excess dimensions. Using the uniform minimum 1 gives no improvement over the trivial capacity 6. Conversely, sampling only one pivot from a three-pivot block leaves exactly two invisible dimensions before intersection, regardless of that pivot's precision. This is why selectively buying bits and selecting addresses are different decisions.

These are certificates for a proposed block chart or proof analysis with the true blocks visible. They do **not** provide a new way to discover hidden blocks, alter the exact acceptance test, or claim a better factoring exponent.

## Transfers and stop signs

1. **Arithmetic tensor geometry:** local scales are additive log contributions to a named nonzero integer, not interchangeable estimates. The exact zero test and the finite height bound are separate proof obligations. In [absolute-shtuka finite comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tate-thickness/README.md), analogous local residues do not by themselves establish any global product inequality or identify a shtuka. A candidate transfer needs an actual nonzero global object with a proved height bound. A formal analogy to the resultant is insufficient.
2. **Actual-prime Gilbreath:** the [interior position and factor reports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-interior-position-versus-factor-anchor.md) separated one named gap lower bound from a CRT phase anchor; the two bills \(\Delta(I)\) and weighted precision give a rigorous linear counterpart. The absolute-value difference map is nonlinear, so neither rank-nullity nor the resultant transfers to it. A possible exact finite test is to separate missed *addresses* from weak *reports* in a fault certificate, without claiming uniform renewal.
3. **Triangular halting-clock / marked quotient:** [the ordinary-Aut event-time rail](https://github.com/eliottcassidy2000/math/blob/23f2d3694ff386b0636955e7000e405760a1412d/research/fermat-effective-halting-ordinary-aut-one-fixed-field.md) and [the short-window plateau readout](https://github.com/eliottcassidy2000/math/blob/d56eb427e406f9ccc7a4df34d5daf9f0beb1150e/research/fermat-triangular-plateau-all-prefix-distance-and-mixed-fault-budget.md) keep input promises distinct. A finite transcript can retain all observed constraints and still be missing an intrinsic address. The exact kernel in B is a template for naming that missing rank, not a finite-table halting reduction.
4. **Tournament matrix seams:** a short digit-lattice vector keeps its marked coordinates, and the transpose respects an actual pairing with its source. The three-role tensor packings in Appendix B provide a testbed for the older rule that a matrix contraction has to share its middle labels. They do not make unmarked tournament tilings into matrices automatically.

## Independent small replay

The replay checks the derivative-component identity for \(f=(X^2+1)(X^2+2)\) over F17, 800 pivot examples including descendant spaces, and the weighted-cost toy profile. It does not benchmark either factoring algorithm.

```js
function run() {
function rank(rows) {
 const B=[];for(let x of rows){for(let i=0;i<B.length;i++)if(x&(1<<B[i][0]))x^=B[i][1];if(x)B.push([31-Math.clz32(x),x]);}
 return B.length;
}
function pivots(rows,r){const V=rows.slice(),P=[];let h=0;for(let j=0;j<r;j++){let k=V.findIndex((x,i)=>i>=h&&(x>>j&1));if(k<0)continue;[V[h],V[k]]=[V[k],V[h]];for(let i=0;i<V.length;i++)if(i!==h&&(V[i]>>j&1))V[i]^=V[h];P.push(j);h++;}return [V.slice(0,h),P];}
let state=67623;const rand=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return (state>>>8)%n;};
let checked=0;
for(let rep=0;rep<800;rep++){
 const r=2+rand(7),labels=Array.from({length:r},()=>rand(4)),Cs=[...new Set(labels)].map(c=>Array.from({length:r},(_,i)=>i).filter(i=>labels[i]===c));
 const W=Cs.map(C=>C.reduce((m,j)=>m|(1<<j),0));
 const [V,P]=pivots(W.concat(Array.from({length:rand(8)},()=>rand(1<<r))),r);
 const I=P.filter(()=>rand(2)),inner=V.filter(()=>rand(2)),Vp=W.concat(inner);
 const Ds=[];let delta=0;
 for(const C of Cs){
  const q=P.filter(x=>C.includes(x)),m=I.filter(x=>C.includes(x));if(!q.length)throw Error("block without pivot");
  delta+=q.length-1-Math.max(0,m.length-1);
  for(const x of m.slice(1))Ds.push([m[0],x]);
 }
 const map=x=>Ds.reduce((z,[a,b],i)=>z|(((x>>a)^(x>>b))&1)<<i,0);
 if(V.length-rank(V.map(map))-W.length!==delta)throw Error("invisible excess");
 if(rank(Vp)-rank(Vp.map(map))-W.length>delta)throw Error("descendant excess");
 checked++;
}
function spend(weights,u){let best=[0];for(const w of weights){let M=Array(best.length+w.length-1).fill(Infinity);for(let a=0;a<best.length;a++)for(let k=0;k<w.length;k++){let cost=w.slice(0,Math.ceil(k/2)).reduce((s,x)=>s+x,0);M[a+k]=Math.min(M[a+k],best[a]+cost);}best=M;}return best.map((x,i)=>x<=u?i:0).reduce((a,b)=>Math.max(a,b));}
if(spend([[140,20,3,1],[95,10,2],[90,5]],200)!==3)throw Error("weighted budget");
const z=[4,13,7,10];let n=0;for(const r of z){for(const s of z){let q=1;for(const t of z)if(t!==s)q=q*(r-t)%17;const u=z.filter(t=>t!==r).reduce((a,t)=>a*(r-t),1);if(((q-(r===s?u:0))%17+17)%17)throw Error("component polynomial");n++;}}
return {pivotCases:checked,componentChecks:n,maximumRankInExample:3};
}
console.log(run());
```
