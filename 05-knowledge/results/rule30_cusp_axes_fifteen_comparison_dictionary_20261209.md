# Two cusp axes and fifteen joint comparisons: a Rule 30 complexity test

**PROVED:** the exact finite-word reachability and completion law; a six-site symplectic dictionary and a classification of its fifteen isotropic tests. **FINITE-EXACT:** the first three Boolean jets in the three-step Rule 30 context, including the residual triples and the minimum third-order repair. No claim on the single-seed Rule 30 prizes, a universal complexity invariant, or a Fueter–Pólya proof.

**Inheritance.** The two axes come from the [Fueter–Pólya boundary tests](fueter_polya_pole_orders_and_quadratic_cusp_20261209.md): pole depths allowed at a marked place versus the count of distinct surviving integral values under a real budget. The older Rule 30 work separates an actual input torsor from its quotient: [the August moving-observer atlas](../../07-reflections/sop-trace-torsors-rule30-odometer-and-moving-observer-codex-20260815.md), [THM-3463 on Mealy sections](../../01-canon/theorems/THM-3463-rule30-mealy-section-suffix-parity-current-and-complexity-boundary.md), [THM-4013 on failed finite history and actual routed repair](../../01-canon/theorems/THM-4013-rule30-depth-fifteen-history-failure-and-adaptive-routed-repair.md), and [THM-4204 on inverse boundaries](../../01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md). We use the [free-bits incidence geometry](free_bits_signed_incidence_20261028/THEORY.md), [Petersen/Richelot marks](mazur_integral_torsion_lifts_and_petersen_richelot_20261209.md), and [signed tournament contexts](session320_second_moments_and_native_contexts_20261113/SIGNED_TOURNAMENT_CONTEXTS.md). The present fifteen probes are **not** fifteen rows of temporal history. For left-permutivity in context, see [Kopra and collaborators](https://www.utupub.fi/bitstream/handle/10024/174540/1/1-s2.0-S0304397522007502-main.pdf).

## 1. Reachability and distinct responses are two different axes

Read a local comparison as a map together with an admissible input cut and a budget, not as its alphabet size alone.

* **Reachability:** which requested targets have a witness with the chosen boundary or already fixed marks? In the rational cusp this was whether a negative valuation can be hit at \(p\); in the torus-free finite spatial CA test below it is whether a word can be forced after the right boundary is fixed.
* **Distinct response:** how many different targets survive the cut and budget? In the integer cusp this was a count of values, not lattice points. In a finite tournament chart it is the number of distinct values of a chosen tournament invariant among actual completions, not the number of completions. For Rule 30 later in this note it is the number of distinct observer profiles, with the observer's allowed derivative order as a budget.

For Rule 30, \(f(a,b,c)=a\oplus(b\lor c)\). The \(t\)-step local map has the form \(x_0+G_t(x_1,\ldots,x_{2t})\) over \(\mathbb F_2\): inductively the leftmost input occurs only in the first predecessor and enters it permutively. For a spatial output word of length \(m\), fix the rightmost \(2t\) input bits in its \(m+2t\) cone. Starting at the rightmost output, solve for precisely one input bit at each step, from right to left. Thus every requested word is reached **once per right boundary**, hence has exactly \(2^{2t}\) preimages. This is a usable common marked frame, not just a marginal count. The time-axis counterpart reuses the same fact: fix the right-side initial bits through position \(t\); central trace bits at times \(0,\ldots,t\) determine \(x_0,x_{-1},\ldots,x_{-t}\) uniquely, in that order. These observations range over arbitrary initial words, not the trace of the fixed lone seed.

The linear Rule 90, \(f_{90}(a,b,c)=a\oplus c\), has **identical** reachability, spatial image sizes, and boundary-fiber counts at every \(m,t\). Its Boolean second derivatives vanish. For Rule 30 they need not. Thus even these two exact axes together do not classify nonlinear complexity.

There is a comparably small tournament control. A new vertex over a named three-vertex core gives eight attachment words, all attainable; any \(s\) specified attachment bits have \(2^{3-s}\) completions for either core. For a transitive core the path counts on the eight completions are \(1,3,5\) with multiplicities \(4,2,2\). For a cyclic core they are \(3,5\) with multiplicities \(2,6\). One counts by testing the 24 oriented vertex orders for each attachment word. Thus the fully reachable arc axis does not determine even the support, much less the multiplicities, of the Hamiltonian readout. An orientation after a marked exchange is a relation on the attachment chart; the path count after closing the whole graph is a different observer.

## 2. All fifteen comparisons on the actual three-step Rule 30 cone

Take \(t=3\), fix the leftmost variable to 0, and write \(G=G_3\) on the six remaining bits \(w_1,\ldots,w_6\); the omitted variable still recovers full output reachability. For a bit mask \(a\), let \(D_aG(w)=G(w+a)+G(w)\). The fifteen pair probes are \(D_{e_i}D_{e_j}G(w)\) for \(i<j\), the edges of a named \(K_6\). With the spatial order held fixed they can be read as 15 binary arc marks, if desired, by orienting edge \(ij\) relative to that baseline. They are not intrinsically oriented on an unmarked set.

The exact answer on the 64 contexts is:
| retained observer | distinct signatures |
|---|---:|
| \(G(w)\) alone | 2 |
| value and all six first derivatives | 32 |
| fifteen second derivatives alone | 48 |
| value, six first, and all fifteen second derivatives together | 60 |
| all derivatives through order three | 64 |

In lexicographic pair order \(12,13,14,15,16,23,24,25,26,34,35,36,45,46,56\), the numbers of contexts with nonzero pair response are
\[
              64,32,32,16,16,40,24,8,8,32,16,16,16,16,16 .
\]
All fifteen are active; the first is a constant response, not a missing direction. The two nonsingleton full second-jet fibers, writing masks with bit \(i-1\) for site \(i\), are exactly
\[
                    \{21,37,53\},\qquad \{25,41,57\}.
\]
In particular a single more binary probe cannot repair either size-three fiber. Exactly four unordered pairs of third derivatives repair both, with supports \(135/136,\ 135/146,\ 145/136,\ 145/146\). Eight of the fifteen pair probes, together with the first jet, suffice to reproduce the full 60-class quotient, and seven do not: the four minimal choices keep \(15,16,35,36,45,46\), take one of \(13,23\), and take one of \(14,24\). This distinguishes **the cost of a full audit, the cheapest description of the same quotient, and the cost of lifting out of that quotient**. The counts are for this finite input observer, not an asymptotic Kolmogorov complexity or irreducibility theorem.

If the fifteen derivative **functions** are given at all contexts, they do determine the Boolean polynomial modulo affine terms: in the unique squarefree algebraic normal form, every term of degree at least two is seen in \(D_{e_i}D_{e_j}\) for a pair it contains. The collision above is at a single unknown context, where one receives only fifteen values. This distinction between the joint *map* and the joint *snapshot* is load-bearing.

## 3. All fifteen again: the symplectic quotient

Let \(W=\ker(\sum:\mathbb F_2^6\to\mathbb F_2)\), \(v_0=(1,\ldots,1)\), and \(V=W/\langle v_0\rangle\). Each nonzero vector of this four-dimensional space is represented uniquely by a weight-two mask, hence by one of the fifteen duads. The dot product descends to a symplectic form \(B\); disjoint duads pair to zero. The **fifteen perfect matchings** of \(K_6\) are the fifteen Lagrangian lines: their three duads sum to \(v_0\) upstairs and to zero downstairs. With one site marked, this is the earlier Petersen edge frame for genus-two \(J[2]\). The two collections of fifteen (individual pairs and matchings made of three pairs) play different roles.

For a mask \(w\) define a canonical duad reading on \(V\) by
\[
       \phi_w(\overline{e_i+e_j})=G(w+e_i+e_j)+G(w),\qquad \phi_w(0)=0 .
\]
This uses the chosen weight-two representative. It does not assert that \(G\) is constant on deck pairs. By the first jet it is equivalent to the fifteen pair responses. For a matching \((a,b,c)\), with \(a,b,c\) its weight-two masks, the quotient triangle relation asks for the sum \(\phi_w(\bar a)+\phi_w(\bar b)+\phi_w(\bar c)\). Compared with the actual parallelogram derivative \(D_aD_bG(w)\) on the six-site cube, the discrepancy is **exactly**
\[
                          G(w+c+v_0)+G(w+c),
\]
since \(a+b=c+v_0\). Thus the marked deck bit repairs any attempted use of the quotient triangle as a cube identity. Across the 32 unordered deck pairs, 16 disagree (9 in the even coset, 7 in the odd). The full fifteen-triangle syndrome is never zero for these Rule 30 \(\phi_w\)'s: it has between 4 and 11 nonzero entries, with counts \(5,7,6,6,17,15,4,4\) among the 64 contexts at weights \(4,\ldots,11\), respectively. These syndrome bits are read from the first and second jets and cannot by themselves distinguish their two residual triples.

There is also an **exact theorem about what all fifteen tests would certify if they passed**. For a general \(\phi:V\to\mathbb F_2\) with \(\phi(0)=0\), the fifteen Lagrangian sums all vanish iff
\[
                       \phi(x)=\ell(x)+\epsilon\,q_0(x)
\]
for a linear form \(\ell\), a bit \(\epsilon\), and any fixed quadratic refinement \(q_0\) of \(B\). Indeed the tests say additivity on all orthogonal pairs (dependent pairs are automatic). Choose a symplectic decomposition into two mutually orthogonal planes. This makes \(\phi\) the sum of its restrictions to the two planes; on each plane a normalized function is linear plus a multiple of its coordinate product. Applying the test to \(e_1+e_2\) and \(f_1+f_2\) forces the two coefficients to agree. The converse is exactly the refinement identity. Thus all fifteen tests have rank 10 on the 15 duad values and leave five bits: four linear, one genuinely quadratic. **One nonorthogonal test** separates that last bit if all fifteen have passed. Joint local agreement still needs the right extra comparison, not necessarily a larger sample of the same tests.

The **fifteen Mazur types**, if used as controls, supply a *different* atlas. Read each by \((\text{exponent},|G[2]|)\): cyclic \(n=1,\ldots,10,12\) has the second coordinate 1 or 2 according to parity, and \(C_2\times C_n\) for \(n=2,4,6,8\) has coordinate 4. All fifteen are distinguished. The first coordinate is an actual possible marked cusp width at \(c=1\) on the corresponding modular cover; the second retains the 2-mark sector. There is no intrinsic pairing of these arithmetic types with the unmarked \(S_6\)-transitive duads that preserves those labels. The common idea is **two readouts plus a marking**, not equal sets of fifteen by counting alone.

## 4. Replay and boundary

The exact finite counts above can be replayed with integers and XOR; no probabilistic sample or long-seed prediction is used.

~~~js
const R=n=>Array.from({length:n},(_,i)=>i);
const wt=x=>x.toString(2).split("1").length-1;
const V=R(64).map(w=>{
  let a=[0,...R(6).map(i=>w>>i&1)];
  for(let t=0;t<3;t++)a=a.slice(0,-2).map((x,j)=>x^(a[j+1]|a[j+2]));
  return a[0];
});
const der=(w,b)=>{let o=0;for(let s=b;;s=(s-1)&b){o^=V[w^s];if(!s)return o;}};
const masks=k=>R(64).filter(b=>wt(b)===k);
const pair=masks(2), tril=masks(3), low=[0,...masks(1)], two=[...low,...pair];
const groups=ms=>{
  const m=new Map;
  for(const w of R(64)){
    const key=ms.map(b=>der(w,b)).join("");
    if(!m.has(key))m.set(key,[]);
    m.get(key).push(w);
  }return [...m.values()];
};
const textMask=b=>R(6).filter(i=>b>>i&1).map(i=>i+1).join("");
const combos=(A,k,i=0,P=[])=>k===0?[P]:
    A.slice(i).flatMap((a,j)=>A.length-i-j<k?[]:combos(A,k-1,i+j+1,[...P,a]));
const match=I=>I.length===0?[[]]:I.slice(1).flatMap(j=>
    match(I.slice(1).filter(k=>k!==j)).map(m=>[(1<<I[0])|(1<<j),...m]));
console.log([0,1,2,3].map(k=>groups(R(64).filter(b=>wt(b)<=k)).length));
console.log(groups(pair).length,groups(two).filter(g=>g.length>1));
console.log(pair.map(b=>[textMask(b),R(64).reduce((s,w)=>s+der(w,b),0)]).sort());
console.log(combos(tril,2).filter(m=>groups([...two,...m]).length===64).map(m=>m.map(textMask)));
for(let k=0;k<=15;k++){
 const good=combos(pair,k).filter(m=>groups([...low,...m]).length===60);
 if(good.length){console.log(k,good.map(m=>m.map(textMask)));break;}
}
const hist={};for(const w of R(64)){
 const k=match(R(6)).reduce((n,[a,b,c])=>n+(V[w]^V[w^a]^V[w^b]^V[w^c]),0);
 hist[k]=(hist[k]??0)+1;
}console.log(hist);
~~~

The next mathematical step is to replace this one-cone certificate by a **composition law for the marked response and deck sidecar** under the older Rule 30 Mealy/current recursions. Reachability alone is already exact and does not buy that law; counting distinct outputs at a budget is not a substitute for it. The same caution applies to tournament seams, cusp pole tests over separate primes, and the search for one integral Frobenius comparison.
