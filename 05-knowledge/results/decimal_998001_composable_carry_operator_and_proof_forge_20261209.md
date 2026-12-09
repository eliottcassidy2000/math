# Decimal tricks as proof tools: a carry operator, a covariance decoder, and a working atlas

**PROVED:** the 998001 denominator tower has an exact composable conditional operator on whole windows; its integral Smith form and coprime contraction are explicit. **FINITE-EXACT:** a second-moment decoder on all 64 radix-nine phases, and the optimal sizes of two adaptive sidecars on the 998001 actual aligned two-block phases of \(1/999^3\). The survey below distinguishes worked techniques from scoped continuations. No extrapolation to prime cancellation, the Chan–Pak spectrum, or lone-seed Rule 30 is made.

## 1. One formula for all windows, not just the single missing block

Use \(B\) as printed block radix, \(M=B-1\), \(X=B^L\), and a normalized old remainder \(x\in[0,1)\). Its next \(L\) blocks give the integer \(w=\lfloor Xx\rfloor\). At the next compatible denominator level the \(M\) equally weighted lifts are \((x+j)/M\), \(0\le j<M\). The lifted window is exactly
\[
              \left\lfloor\frac{w+Xj}{M}\right\rfloor .
 \tag{1}
\]
Indeed \(Xx-w\in[0,1)\) cannot cross the next integer in dividing an integer by \(M\). Thus a whole printed window, not the full remainder, already specifies the conditional law of the whole next lifted window. For \(B=1000\) or \(9\) these are the compatible remainder fibres of the actual reciprocal towers, not independent consecutive-time digits. The [prior complement rule](decimal_998001_complement_lift_and_digit_cubes_20261209.md) is the special case \(L=1\). The [missing-pair graph](decimal_998001_cube_carry_graph_20261209/README.md) is a different object: it records impossible neighboring words at a level, not the distribution after one denominator lift.

For any integer \(m\ge1\) define the row-stochastic matrix \(K_m^{(X)}\) by (1) with \(M=m\); this also makes sense without a reciprocal realization. Dropping the fixed \(X\) in notation, there is an exact semigroup
\[
                        K_m K_n=K_{mn}.
\]
Under two successive lifts the combined digit is \(j+mk\), visiting every \(0,\dots,mn-1\) once; the integer quotient is unchanged by doing the division in two stages. Every \(K_m\) is doubly stochastic, since \(m v+r\), \(0\le r<m\), reads the incoming states at \(v\) modulo \(X\) with multiplicity. This is a one-window carry law. [Diaconis–Fulman's carries matrices](https://arxiv.org/abs/0806.3583) suggest the semigroup viewpoint, but their addition-carry matrices are not being identified with this finite operator.

## 2. Integral classification and an exact contraction

The transpose scaled by \(m\) is the integer append operator
\[
 (D_m f)(v)=\sum_{r=0}^{m-1} f(mv+r\bmod X).
\]
It includes the repo's binary stencil before the two special edits. Write \(g=\gcd(m,X)\), \(N=X/g\), \(a=m/g\). Its **Smith form** has nonzero factors \(1\) repeated \(N-1\) times and \(a\) once, followed by \(X-N\) zeros. Proof: the starts and ends of all windows are at boundaries of blocks of size \(g\); the \(g\) columns of each such block are identical. Identical rows also reduce to one per distinct start. After these unimodular differences and a row permutation the remaining matrix is cyclic convolution on \(N\) coordinates by \(1+z+\cdots+z^{a-1}\). Its cokernel is the quotient by that polynomial in \(\mathbb Z[z]/(z^N-1)\). In the quotient \(z^a=1\), and \(z^N=1\); coprimality forces \(z=1\). Then the only relation is \(a=0\), giving \(\mathbb Z/a\). In particular binary append on an even grid has a saturated image of rank \(X/2\); the unedited decimal 999-append on a million cells is rationally invertible and costs only one integral index of 999. More generally the rank after \(r\) steps is \(X/\gcd(m^r,X)\).

There is a conjugacy that keeps the phase only in the nonconstant component. Let \(\Delta f(v)=f(v)-f(v-1)\) on the cyclic grid and \(P_m f(v)=f(mv+m-1)\). Then
\[
                 D_m\Delta=\Delta P_m,
\]
by telescoping the \(m\) terms. For coprime \(m,X\), \(P_m\) is a permutation and \(\Delta\) is an integral isomorphism from the integer lattice modulo constants to the zero-sum lattice. Thus the centered *unnormalized* update has no remaining integral defect at all. On centered real vectors choose the unique zero-mean primitive under \(\Delta\). Its \(\ell^p\) norm, for any \(1\le p\le\infty\), contracts **exactly** by \(m^{-1}\) per normalized lift. This is stronger and more precise than cancellation of unmarked counts. At a time \(r\) with \(m^r\equiv1\bmod X\), the normalized operator is exactly \(m^{-r}I+(1-m^{-r})J/X\); separate full blocks of \(X\) in the append sum. If \(d\mid X\) and \(\gcd(m,X)=1\), reporting \(w\bmod d\) gives exactly \(K_m^{(d)}\), since each lift is \(m^{-1}(w-r)\bmod d\) for one \(0\le r<m\). The residue may be requested only at the precision at which it is used.

## 3. Only ask for the joint second moment when the cube report ties

Take \(B=9,L=2\), hence 64 observed phase codes from \(1/8^3\). A one-native-digit cube score on each slot is \(C(9a+b)=a^3+b^3\). It gives 41 reports: 18 singleton fibres and 23 reversal pairs. We want a conditional carry measurement that repairs those ties without directly looking at which digit came first.

For **any** number of levels, individual-position marginal laws depend only on the old digit in that position. First shift the remainder by the appropriate radix power; multiplication by \(B\) permutes every refinement fibre, so this commutes with uniformly lifting. Then apply the one-block law. Consequently the conditional **mean** of any sum of the same function of each digit is permutation-blind at every lift depth. This is an exact marginal identity, not a numerical near-miss. But the squared sum contains a cross term: reading its second moment also reads the covariance that the marginal data cannot see.

On the actual phase set, one lifted second moment resolves **22 of the 23** reversal pairs. The sole pair \(16,64\) (base-nine strings \(17,71\)) agrees even in its entire one-lift score distribution. The two-lift second moment resolves all 23. Thus after reading the current score, do nothing on singleton reports; for each doubleton ask one binary threshold between the known second moments at the first suitable depth. The extra bit has to be requested at depth two only for the single common score 344. It is an optimal adaptive **one-bit** decoder when a tie exists. Here “depth” means denominator levels, not time steps. If one insists on a fixed bank of simple yes/no questions about counts of individual future scores, at the first or second lift, the finite optimum is three:
- at the first lift: is score 1 present?
- at the first lift: is score 637 present?
- at the second lift: does score 341 occur at least twice?

No two such fixed thresholds distinguish every tied pair. This is a direct case of joining a cheap scalar report to a relational second moment without retaining the whole distribution; it is distinct from the [six-vertex adaptive tournament panel](tournament_entropy_six_probe_panels_20261202/README.md), though both can use the same decision-theoretic compiler.

## 4. At decimal width, distinguish the two meanings of “cube the block”

On the **998001** aligned two-block states of \(1/999^3\), there are two different computations:

| report of two three-digit blocks \(a,b\) | distinct reports | largest ordered phase fibre | optimal worst-case extra binary replies |
|---|---:|---:|---:|
| \(a^3+b^3\), cubing the whole block values | 498907 | 6 | 3 |
| \(C_{10}(a)+C_{10}(b)\), cubing their six decimal digits separately | 2367 | 2217 | 12 |

Here the sidecar can be chosen after observing the report. The lower bounds follow from a largest fibre; the upper bounds send the rank within that admissible fibre. The exact integer enumeration below uses the Beatty window inverse, not heuristic time sampling. In the first row, the six orderings of \((167,436),(228,423),(255,414)\) all occur and share score 87539319, the classical [third taxicab example](https://sites.math.rutgers.edu/~tunnell/courses/574/574-S19/taxi.pdf). There are eight six-element fibres. For the digitwise score a maximal fibre occurs at 954. Padding with zeros does not affect that statistic.

For the whole-block case there is an economical **divisor** implementation, avoiding a dictionary over the million states. Given a positive cube sum \(z\), let \(s=a+b>0\). Then \(s\mid z\), \(ab=(s^3-z)/(3s)\), and the corresponding quadratic determines the unordered pair. Test discriminant, digit range, and the reciprocal admissibility inequality; ask only for the surviving divisor rank and, when both reversals occur, one orientation bit (or rank directly among surviving ordered states). This uses [THM-463's split-axis divisor criterion](../../01-canon/theorems/THM-463-two-cube-representations-are-a-divisor-property-on-the-split-axis.md). In particular the worst ordered fibre in any such block radix is bounded by \(2d(z)\); the zero score is separate. A static alternative with orientation known is \(s\bmod85\): 85 is the least modulus that distinguishes different surviving \(s\)'s for this decimal clock. The gap between a static residue and an adaptive divisor rank is a genuine cost difference. It should not be transferred to the digitwise row, which works on six separate digits.

## 5. A survey of transfer techniques and what to do with each

| Source already in the repo | Transfer / exact test |
|---|---|
| [Reciprocal complement lift](decimal_998001_complement_lift_and_digit_cubes_20261209.md) | **Done:** broaden the one-symbol deficit into a semigroup on entire windows. This separates refinement from time adjacency. |
| [Binary missing-pair stencil and entropy seam](decimal_998001_cube_carry_graph_20261209/SPECTRAL.md) | **Done in the unedited stencil:** compute integral rank, torsion, and the phase-preserving conjugacy for any multiplier and grid. For seam edits, insert the known finite-rank correction in the carry basis instead of taking every absolute value separately. |
| [Fresh re-marking and guarded two-port quotients](fresh_remarking_quotient_and_divisor_arrangements_20261026.md) | **Done in the carry model:** a scalar can be retained at first and its joint second moment queried only on a tied fibre. Next test the minimum joint observer under both time shift and denominator lift, not just one of them. |
| [Tournament entropy probe panels](tournament_entropy_six_probe_panels_20261202/README.md) | **Done as a portable compiler:** each observable covers the pairs it separates; optimize fixed threshold banks by hitting those pairs. With the present cube the optimum is three fixed threshold bits versus one routed bit. |
| [Taxicab–Moser divisor axis](../../01-canon/theorems/THM-463-two-cube-representations-are-a-divisor-property-on-the-split-axis.md) | **Done:** reconstruct all whole-block candidates from divisors before requesting a mark. This is a much smaller completion than assigning a rank in the ambient alphabet. |
| [Signed lift and period 64](decimal_998001_radix9_gray_tournament_clock_20261209.md) | Keep the actual time action and the new conditional operator as two generators. Test a composed query by its position and level; do not average the phase before applying the query. |
| [64–20–10 first-return construction](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md) | Compute period and return costs on the **marked** subcycle first. Its quotient may be clocked by deliberately nonconstant waits, even where no uninterrupted quotient exists. The repaired cube digits can locate the marked phase without a two-block ordered read. |
| [Golden 8–9 square seam](square15_golden_seams_zeckendorf_three_bit_selector_20261209.md) | Transfer the idea in the reverse direction: bound the contracting error by a cylinder gap to fetch longer Fibonacci suffixes only on demand. Literal endpoint arithmetic still supplies the high parameter. |
| [Zeckendorf phase triangle and norm fibres](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) | Combine exact phase cut inequalities with a requested residue register. Use a mock controller on products of these two charts to test whether the carry relation stays closed under composition. A finite residue alone cannot predict the golden carry. |
| [Lucas divisor observers](reciprocal_lucas_carriers_20261028/README.md) | Separate homogeneous phase from simultaneous divisibility by computing the LCM of the active clocks. In the new grid the divisor quotient \(d\mid X\) can actually be postponed, so no need to carry a product register from the beginning. |
| [2047 repunit cross-base transfer](decimal_2047_dual_repunit_20261208/README.md) | Use the exact common congruence first, then CRT the **residual carry**, not the whole digit word. The new Smith formula distinguishes a true integral extra index from a coincidence of period sizes. |
| [Aliquot 20q and log-zeta exponent filters](aliquot_20q_balanced_log_zeta_20261209.md) | A four-row exponent stencil has signed sources and a boundary term, but no guaranteed analytic positivity. Use the carry conjugacy as a model for which centered subspace to compare; then test actual prime-power weights separately. |
| [Physical Kaprekar tournament shelf](chanpak_kaprekar_decimal_20261123/DECIMAL-SHELF.md) | The physical append operates on two path-cover coordinates, not only its printed height. Carry only the missing coordinate across requested decimal composition, then check literal adjacency via the two-port theorem; do not infer it from the decimal label. |
| [Short-window prime-product aliases](grh_prime_product_lattice_and_frequency_hybrid_20261209.md) | Try the same order of operations: identify the integral coincidence bucket, use the available phase to separate that bucket, and only then square. The current finite carry law proves nothing about the marked prime signs. |
| [Prime Pascal source/sink thinning](grh_pascal_source_sink_no_escape_all_orders_20261209.md) | Compare two exactly composable positive transport matrices; take a difference before estimating the norm. Here the primitive gives an exact centered contraction; an independent arithmetic statement would be needed to put the signed prime rows in that same norm. |
| [Three-rail square-sum stitch](ternary_ferrers_square_sum_splice_20261209/README.md) | Use a scalar equality to select a possible splice, then use only the marked component incidences needed to certify its path. This parallels divisor-ranked recovery: algebraic solutions are screened by the *actual* phase constraints. |
| [All-base digit-power mixing](all_base_digit_powers_modular_mixing_and_basins_20261208.md) | Distinguish stationary modular mixing from the basin of one iterate. Joint report loss does not erase a conserved modulus; quantify both with the conditional window matrix instead of treating an orbit as independent uniform digits. |

The session's strongest portable rule is specific: **take the discrete primitive on a centered component, or measure the joint term on a collision fibre, according to the information the next operation actually needs.** Each proof above makes one of those repairs exact.

## Reproducible finite checks

~~~js
const R=n=>Array.from({length:n},(_,i)=>i);
function analyze(B, score, block){
 const m=B-1,X=B*B,len=m*m,D=m**3,K=new Float64Array(len), disq=new Uint8Array(1000);
 for(let q=0;q<len;q++){
  const W=Math.floor(X*(1+m*q)/D),a=Math.floor(W/B),b=W%B;
  K[q]=(score[a]+score[b])*X+W;
 }
 K.sort();
 let hist={}, best=0, example=[],groups=0;
 for(let i=0;i<len;){
  const s=Math.floor(K[i]/X);let j=i+1;while(j<len&&Math.floor(K[j]/X)===s)j++;
  let n=j-i;groups++;hist[n]=(hist[n]??0)+1;
  if(n>best){best=n;example=[s,Array.from(K.slice(i,Math.min(j,i+6)),z=>z%X)];}
  if(block&&n>=2){
   const A=Array.from(K.slice(i,j),z=>z%X), sum=A.map(x=>Math.floor(x/B)+x%B);
   for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(sum[x]!==sum[y]){const d=Math.abs(sum[x]-sum[y]);for(let M=2;M<Math.min(1000,d+1);M++)if(d%M===0)disq[M]=1;}
  }
  i=j;
 }
 return {groups,hist,best,example,minSumMod:[...disq].slice(2).indexOf(0)+2};
}
const score=w=>[...String(w)].reduce((s,j)=>s+Number(j)**3,0);

const assert=(b,m)=>{if(!b)throw Error(m);};
const block=analyze(1000,R(1000).map(w=>w**3),true);
const digits=analyze(1000,R(1000).map(score),false);
assert(block.groups===498907&&block.best===6&&block.minSumMod===85&&block.hist[6]===8,"cube-of-blocks census");
assert(digits.groups===2367&&digits.best===2217&&digits.example[0]===954,"digitwise cubic census");
for(let X=2;X<=11;X++)for(let m=1;m<=6;m++)for(let n=1;n<=6;n++)for(let w=0;w<X;w++)
 for(let j=0;j<m;j++)for(let k=0;k<n;k++)
  assert(Math.floor((Math.floor((w+X*j)/m)+X*k)/n)===Math.floor((w+X*(j+m*k))/(m*n)),"exact carry composition");
{
const b=9,X=b*b,m=b-1,R=n=>Array.from({length:n},(_,i)=>i);
const C=w=>(w/b|0)**3+(w%b)**3;const codes=R(64).map(q=>Math.floor(81*(1+8*q)/512));
const app=(w,r)=>{const D=m**r,M=new Map();for(let j=0;j<D;j++){const c=C(Math.floor((w+X*j)/D));M.set(c,(M.get(c)||0)+1)}return M};
const P=new Map();for(let w of codes){let x=C(w);P.set(x,[...(P.get(x)||[]),w]);}
const pairs=[...P.values()].filter(p=>p.length>1);

 const scoreSet=[...new Set(R(81).map(C))];
 const equal=(a,b)=>scoreSet.every(c=>(a.get(c)||0)===(b.get(c)||0));
 assert(P.size===41&&pairs.length===23,"phase score support");
 const hit=pairs.filter(([x,y])=>equal(app(x,1),app(y,1)));
 assert(hit.length===1&&hit[0].join()==="16,64"&&pairs.every(([x,y])=>!equal(app(x,2),app(y,2))),"adaptive lift cost");
 const moment=(w,r,k)=>[...app(w,r)].reduce((a,[u,n])=>a+n*u**k,0);
 assert(pairs.every(([x,y])=>[1,2].every(r=>moment(x,r,1)===moment(y,r,1))),"mean blindness");
 assert(pairs.filter(([x,y])=>moment(x,1,2)===moment(y,1,2)).flat().join()==="16,64","unique second-moment first-level tie");
 assert(pairs.every(([x,y])=>moment(x,2,2)!==moment(y,2,2)),"joint second-moment decoder");
 const K=[1,2].flatMap(r=>scoreSet.flatMap(c=>{
  const v=codes.map(w=>app(w,r).get(c)||0),cuts=[...new Set(v)].sort((a,b)=>a-b).slice(1);
  return cuts.map(t=>[r,c,t,pairs.reduce((z,[a,b],j)=>z+((((app(a,r).get(c)||0)>=t)!==((app(b,r).get(c)||0)>=t))?2**j:0),0)]);
 })).filter(x=>x[3]);
 const T=2**pairs.length-1, pick=[[1,1,1],[1,637,1],[2,341,2]];
 assert(pick.reduce((s,a)=>s|K.find(row=>row.slice(0,3).join()===a.join())[3],0)===T,"three binary fixed queries");
 assert(!K.some(a=>K.some(b=>(a[3]|b[3])===T)),"no two threshold queries");
}
console.log("carry composition, base-nine selectors, and full decimal census passed");
~~~
