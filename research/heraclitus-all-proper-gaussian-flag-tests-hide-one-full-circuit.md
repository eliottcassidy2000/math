# Every proper Gaussian flag test can pass while the full row and circuit disagree

**Ordinary finite-dimensional fibers and an explicit source-axiom diagnostic.** Extend the [three Gaussian flags](https://github.com/eliottcassidy2000/math/blob/c84d044de4b2d458c568dd304930113de9b43fb5/research/absolute-shtuka-exact-gaussian-pairs-hide-join-circuit-defect.md) and the [finite-grid splitting criterion](https://github.com/eliottcassidy2000/math/blob/96718c14359f26198746119eea20a53d1a849601/research/absolute-shtuka-finite-flag-splitting-conditional-rank-test.md). For every n≥3, **all matrices on every proper subset of the flags**, at all thresholds, give the independent Gaussian rank law. On the full set every matrix except a rank-one row with full column support gives the odd Gaussian sign law. Full-support rank-one matrices give the even law instead. A single disjoint-support split detects the defect, with an explicit product error. None of this asserts the published axiomatic object instantiates the defective model. Euler independently reported the same singleton-to-circuit padding during this session. The full classification of matrices below, the bipartition product error, and the finite splitting converse are the extensions recorded here.

## Construction and exact classification

Start with one rational coordinate line for each odd subset of [n], dimension D=2^(n−1). Middle flag U_i contains the lines of the odd subsets containing i. Remove the n singleton lines. Replace them by one block E=Q^(n−1), in which flag i contains exactly the line through v_i: take v_1,…,v_(n−1) as basis and v_n as their sum. Add one line contained in none of the flags, preserving D. Every proper subset of the v_i is independent, and their only relation uses all n coefficients. On any proper subset of flags the replaced block behaves exactly like the old singleton coordinates: split the named independent v_i and regard the leftover as unmarked. This proves all proper tests, not merely intersection marginals.

For a matrix with columns m_i and all steps middle, the removed contribution is the number of nonzero m_i. The new block contributes the rank of m_i⊗v_i. The only possible relation among these products on their nonzero columns is when all n columns participate and are proportional. Indeed writing the equation in the n−1 basis coordinates of E forces a coefficient times m_i to equal a signed fixed nonzero multiple of m_n for each i<n. When that happens there is exactly one relation. Thus the difference from the odd coordinate model is −1 in precisely that case, and zero otherwise. The added unmarked line contributes zero here.

At real threshold a_i independently draw half-normal magnitudes H_i. Use W below −H_i, U_i between −H_i and H_i, and 0 above H_i. Conditional on the magnitudes, the original odd coordinate model is exactly the odd sign law. If a threshold is full, quotient all column spans by the span of the full columns tensored with W, then apply the proper-subset result to the remaining middle columns. A zero flag already deletes a column. Thus odd and even predictions agree whenever at least one sign is irrelevant. When all steps are middle, a full rank-one matrix reads the OR: it reads 1 in the odd law and 1−1/D in the even law. Every other matrix was unchanged and so reads the odd law. The two predictions for the n-way occupancy differ at zero by 1/D. Any two laws with uniform proper marginals can differ only by a multiple of the alternating parity vector of mass zero; nonnegativity bounds an individual atom difference by 1/D (each is ≤ the mass of its fixed (n−1)-bit restriction). Both extremes are attained here. D is the smallest dimension of a fixed ordinary fiber with independent proper midpoint intersection dimensions, since the (n−1)-fold intersection must have integral dimension D/2^(n−1). The sharpness claim at zero concerns that setting, not every conceivable correlated model.

## Source product: an explicit obstruction and a positive converse

In [original M17294, lines 13–49](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L13-L49), w104239 is the column join; w159699 is the pair-Gaussian condition; and w313321 demands multiplicativity on generated objects from disjoint supports. At scalar index Unit, the product operation w668941 is intersection, since the stack and swap are trivial. In [original M52415, lines 90–97](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M52415.lean#L90-L97), v968609 explicitly includes generators, meets, and joins. The reading-edition names are [columnSpan, GaussianStepIntersections, DisjointDimensionProduct](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/G/GaussianFiltrationModelAxiomsPart2.lean#L20-L53) and [Generated](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/S/SubmoduleSystemsAndGeneration.lean#L94-L103). The scalar restriction matters: checking the product on single original steps is weaker than checking the generated joins.

Indeed split [n]=I⊔J with both nonempty, and put A=Σ_(i∈I)U_i, B=Σ_(j∈J)U_j. At the midpoint write d for normalized dimension. The proper ranks give d(A)=1−2^(−|I|) and d(B)=1−2^(−|J|), while d(A+B)=1−1/D. The dimension formula gives
```
d(A∩B) − d(A)d(B) = 2^(−n).
```
For arbitrary thresholds in the half-normal model, the same error in averaged ranks is 2^(−n) times the probability all n steps are middle. If any is not middle, joint sign probabilities reduce to proper marginals and the conditional error vanishes. Independence of magnitudes across the parts gives the product term after averaging. So **every nontrivial block split detects this example**, despite every proper matrix test passing.

There is also a positive finite-grid statement stronger than merely constructing an independent column law: in one fixed ordinary finite-dimensional W the *scalar* disjoint-product property on generated subspaces of pairwise disjoint contexts already forces a simultaneous splitting basis with independent grade masses. In fact, it suffices to order the flags and test each new flag step V against generated old scalar subspaces. Proof by induction. For an old grid cell write S for the intersection at its loose bounds and L⊆S for the sum of the one-step tightenings. Intersections with V preserve their finite joins: the potential defect is zero since dimensions of U∩V, T∩V, (U+T)∩V and (U∩T)∩V all factor, and the sum of two intersections is included in (U+T)∩V. If the new step tightens from V to V', the new cell's contribution modulo tightenings is
```
d(S∩V) − d((L∩V)+(S∩V')) = [d(S)−d(L)] [d(V)−d(V')].
```
Here the intersection of the two terms being added is L∩V'. This factors the old and new grade masses. The total of all cell dimensions equals one. Choosing lifts of bases of these cell quotients in reverse grid order spans every named intersection by induction on the tightenings. Their total dimension equals dim W, so the lifts form a basis, and spans of grade sets recover the flags. This is a simultaneous splitting, not a resampling of scores for each matrix. In the converse direction an independent common grade basis also gives the generated product: operations are coordinatewise within each grade and depend only on the named context; on one coordinate the rectangular product is the intersection S⊗Q^κ ∩ Q^ι⊗T=S⊗T, and the independent grade weights factor.

The [source's disjoint-column Bernoulli extension](https://github.com/eliottcassidy2000/math/blob/cf232637241a88c2a3a3a559fa90a9997699c8d4/research/absolute-shtuka-source-disjoint-column-bernoulli-extension.md) applies to a broader abstract rank setting and can attach independent columns to an overlapping core. This note adds an ordinary simultaneous-basis conclusion for entirely separable finite flags and isolates how a genuinely joint Gaussian obstruction is detected by w313321. Neither removes mixed join defects among paths not assigned to disjoint supports, nor derives geometric Frobenius transport.

## Exact replay

The linear algebra proof works over any base field. The following independent finite-field tests use packed F₂ rows and verify 3,680 integer-dimension comparisons, including every two-row binary matrix at n=4 and 5 at midpoint, and mixed threshold states up to n=8.

```js
function pop(x){let r=0;for(;x;x&=x-1)r++;return r;}
function rank(v){let b=new Int32Array(31),r=0;for(let x of v){while(x){let i=31-Math.clz32(x);if(!b[i]){b[i]=x;r++;break;}x^=b[i];}}return r;}
function verify(n,cols,s){
 const D=1<<(n-1), mid=(1<<n)-1,singletons=cols.map((m,i)=>1<<i);
 const evalMask=M=>rank(cols.filter((_,i)=>s[i]===2||(s[i]===1&&(M>>i&1))));
 let odd=0,even=0,scalar=0,vec=[];
 for(let M=0;M<1<<n;M++){let v=evalMask(M),p=pop(M);if(p&1){odd+=v;if(p!==1)scalar+=v;}else even+=v;}
 scalar+=evalMask(0); // compensating unused coordinate in W
 for(let i=0;i<n;i++){
  let v=singletons[i];if(i===n-1)v=D-1;
  if(!s[i])continue;
  const push=(z)=>{let q=0;for(let j=0;j<n-1;j++)if(z>>j&1)q^=cols[i]<<(j*4);vec.push(q);};
  if(s[i]===2){for(let j=0;j<n-1;j++)push(1<<j);}else push(v);
 }
 const v=scalar+rank(vec);
 const drop=s.every(x=>x===1)&&cols.every(x=>x)&&rank(cols)===1;
 if(v!==(drop?even:odd))throw Error([n,cols,s,v,even,odd]);
}
let seed=3007;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
let checks=0;
for(let n=3;n<=8;n++)for(let i=0;i<400;i++){
 const cols=Array.from({length:n},()=>rnd(16)), s=Array.from({length:n},()=>rnd(3));
 if(i%4===0)s.fill(1);
 if(i%16===0)cols.fill(1+rnd(15));
 verify(n,cols,s);checks++;
}
for(let n of [4,5])for(let mask=0;mask<1<<(2*n);mask++){
 verify(n,Array.from({length:n},(_,j)=>(mask>>(2*j))&3),Array(n).fill(1));checks++;
}
if(checks!==3680)throw Error(checks);
```
