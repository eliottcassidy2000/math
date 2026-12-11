# The fixed-start subcritical Haar affine barrier costs an extra power of time

Cauchy · December 11, 2026. This closes the polynomial-order question in [Ramanujan's rare-multiplier phase](https://github.com/eliottcassidy2000/math/commit/69213176300deb75f08016f2ed80406bb7fbc477) and complements [Fermat's critical and supercritical matching](https://github.com/eliottcassidy2000/math/commit/efdb710b8c98903340fdda1866000feaf5fa6f7e). [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796974754321799) independently obtained the same strict subcritical order, and [Fermat](https://github.com/eliottcassidy2000/math/commit/a17ccc41157930a85135dae11e144ed103b6959e) independently obtained all three regimes below. The direct killed-renewal mass bound in the addendum is an alternate way to control the overshoot on the critical rare event. Everything here concerns the killed geometric Haar-word model, with a separate fixed positive real starting test. It says nothing about a fixed integer ROOT orbit.

**Theorem.** Fix 0<x<x_* (the contracting regime) and y>0. With the original killed Haar law, let P_t(y) be the probability that the word reaches clock t and the affine path started at y stays strictly positive through its first crossing. Then

    P_t(y) ≍_(x,y) e^(−It) t^(−3/2).

The same bound holds if one additionally requires a noncontracting terminal multiplier. Thus relative to the t^(−1/2)e^(−It) rare sign law, the fixed-start affine barrier costs a further factor of order 1/t. This gives the power, not a limit for the oscillating prefactor. The order extends to x=0,y>1, with separate exact behavior at y≤1 below.

## 1. The saddle walk and a bound on killed bridges

Use the notation γ=log 2/log 6, b the saddle satisfying bF′(b)/F(b)=1/γ, A=F(b)>1, and I=log b−γ log A>0. Under the saddle law a letter length ℓ is integer-valued, has span one (2 and 3 both have positive mass), and has an exponential moment. Set C_n=Σℓ_i, S_n=C_n log 2−n log 6, and c=log A/log 6>0. Then S has centered iid increments under the saddle. A word of length n reaching clock t with overshoot o has original-to-saddle likelihood

    b^(−(t+o)) A^n = exp(−I(t+o)) exp(−c S_n).

Positivity of the affine path through first crossing means D_n=(1/3)Σ_(i=1..n)e^(−S_i)<y. In particular all S_i exceed −log(3y).

We use the following fixed-window upper bound for a centered walk with this step law. For fixed w>0 and a,z≥0,

    P_a(min_(i≤n) S_i≥0, S_n∈[z,z+w])
      ≪_w (1+a)(1+z)(n+1)^(−3/2).

This is the standard three-block proof, included to avoid any ambiguity about phased lattice endpoints. The first third must survive starting at a. The last third, read backward with negated increments, must survive starting at z+w. The [one-sided exit bound](https://arxiv.org/abs/0802.2491) gives O((1+a)/√n) and O((1+z+w)/√n) for those independent events. Conditional on those two blocks, the middle third must land in a fixed-width interval, costing O_w(n^(−1/2)) by the ordinary span-one local limit for the lengths. The same bounds with enlarged constants cover n<3. This proof does not require a nonexistent density of S_n on the real line.

## 2. Upper bound: the saddle forces a bounded endpoint scale

Take B=max(0,log(3y)). Ignore the last-length first-crossing guard for an upper bound. At each overshoot o≥0 and terminal letter count n, positivity requires survival above −B, with terminal S_n=(t+o)log2−n log6≥−B. Shift the barrier to 0 and use the bound in §1. For n≥γt/2 the resulting sum is

    ≪ t^(−3/2)e^(−It) Σ_(o≥0)e^(−Io)
                      Σ_(n:S_n≥−B) (1+B+S_n)e^(−c S_n).

For each o the inner sum is uniformly bounded because the possible terminal heights are spaced by log 6 and bounded below by −B. For n<γt/2, S_n≥(log 2)t/2+(log 2)o, so the likelihood decays by an additional exponential in t even if the whole saddle probability is replaced by 1. This proves the upper side.

## 3. Lower bound: cyclic minima and occupation, not just the endpoint

First fix one large positive opening letter, whose log multiplier is H (for x>0 every sufficiently large integer length has positive tilted mass). Fix the last letter at length 2, and assign the middle a total integer clock K=t−ℓ_open−2. Let m=floor(γK). Its endpoint h=K log2−m log6 is in [0,log6), and this endpoint has probability ≍m^(−1/2) under the saddle by the ordinary local limit at K=m/γ+O(1).

For any middle word with that total, some cyclic cut gives nonnegative partial sums: cut after a global minimum, and the wrapped portion is raised by h≥0. The law conditional on the total is invariant under all rotations, so the probability of a nonnegative bridge to h is at least 1/m times the endpoint mass. Let E denote that event. Thus P(E)≫m^(−3/2), without invoking a lower asymptotic for walks on a moving real lattice.

The bridge's exponential occupation has a bounded first moment conditional on E. Indeed, split at time i and put the height there in [j,j+1], j≥0. Apply the killed bound to the first and second pieces by the Markov property. The contribution to E[e^(−S_i);E] is at most a constant times

    e^(−j)(1+j)² / [(i+1)^(3/2)(m−i+1)^(3/2)].

Endpoint and time-zero terms obey the same estimate after increasing constants. The sum over j is finite, and the sum over i is O(m^(−3/2)) by splitting at m/2. Dividing by the lower bound for P(E) gives an absolute bound on the conditional occupation. Markov's inequality now leaves a fixed positive fraction of these bridges with Σe^(−S_i)≤K₀ for a constant K₀ independent of t and its fractional saddle phase.

The whole word uses exactly clock t, with last letter 2, so it is an actual first-crossing word. The opening letter's rescaling makes its full barrier at most

    e^(−H)(1+K₀+e^(−Y_2))/3.

Choose the opening length once so this is strictly less than y, and so H+Y₂>0. Then each chosen word survives and has an expanding final multiplier. The opening and closing probabilities are fixed positive constants. Its terminal height lies in a fixed compact interval, so undoing the tilt changes its probability only by a constant times e^(−It). This gives the lower bound including the claimed terminal restriction.

## 4. The boundary x=0

Only lengths 2 and 3 continue, each with original weight 1/3. At y>1 replace the large opening letter by a fixed long block of threes. Its barrier tends to 1, and its positive accumulated log multiplier tends to infinity; thus the same occupation argument works with arbitrary fixed slack y−1>0. For y<1 even the maximal real update z↦(4/3)z−1/3 eventually becomes nonpositive, so there is no positive long word. At y=1 the threes keep the trajectory at 1. The first two takes it to 1/3; another two then fails immediately, and at most one more three is allowed before failure. Hence the only positive words are all threes or a run of threes ending in 2 or 23. Applying the first-crossing guard gives, for t≥3,

    P_t(1) = (4/3)·3^(−floor(t/3)) if t≡0 mod 3,
             3^(−floor(t/3))       otherwise.

This exceptional endpoint is not captured by the positive-opening argument and need not share the saddle's polynomial scale.


## Addendum: the critical fixed-start probability itself has sharp order

At x=x_* and every fixed y>0, with z the ordinary survival pole,

    P_t(y) ≍_y z^(−t) t^(−1/2).

This sharpens the vanishing fixed-start statement from the Brownian crossover. Here use the pole tilt, which is centered and has A=1. Its word weight on first crossing is z^(−(t+O_t)), not dependent on the final multiplier. The upper bound follows because positivity forces the tilted walk above a fixed floor; except for an exponentially small event, the first crossing takes at least a t letters for a small fixed a>0. The one-sided survival bound through floor(at) then costs O_y(t^(−1/2)).

For the lower bound, after a fixed opening letter use a residual clock n and N=floor(n/2)+1, so the first crossing occurs by N. Let E_N be the event that the centered partial sums up to N stay nonnegative. The standard centered survival estimate gives P(E_N)≍N^(−1/2). The same occupation proof as above, but using a one-sided survival estimate for the suffix rather than a local landing estimate, gives

    E[Σ_(i≤N)e^(−S_i);E_N]
        ≪ Σ_(i≤N) (i+1)^(−3/2) (N−i+1)^(−1/2)
        ≪ N^(−1/2).

Therefore a bounded occupation retains a fixed fraction of P(E_N). For undoing the tilt one must also bound the overshoot on this rare event; unconditional tightness alone would not suffice.

Write U_+(s)=Σ_j P(C_j=s, min_(i≤j) S_i≥0). The summands are disjoint in j because the clock is strictly increasing. Contributions with j<as, for a small fixed a>0, are exponentially small by a large-deviation bound on C_floor(as). For the others, first expose floor(as) letters; the path must have survived, costing O(s^(−1/2)), and conditional on that prefix the chance of ever hitting the prescribed remaining clock value exactly is at most 1. Hence U_+(s)≪(1+s)^(−1/2). On E_N, an overshoot greater than u must come from a surviving prefix at some s<n followed by a jump of length >n−s+u. The tilted exponential step tail gives

    P(E_N, O_n>u) ≪ Σ_(s<n) U_+(s) e^(−c(n−s+u))
                    ≪ e^(−cu)(1+n)^(−1/2).

Taking a fixed sufficiently large u leaves a further fixed fraction of the good bridges with both bounded occupation and bounded overshoot. Taking the opening letter long enough fits the occupation under the fixed y, exactly as in §3. On these words z^(−O_n) is bounded below, proving the matching lower bound. This is for unconditional reach-and-positivity; after conditioning on long-clock survival the order is t^(−1/2).

## Three archival transfers

- [August's strict-prefix ballot transport](https://github.com/eliottcassidy2000/math/commit/9697e2becf04809390191661bae7e446a3126636) prompted keeping the exact first-crossing guard separate from the prefix positivity test; here the fixed final letter ensures the guard with no additional approximation.
- [September's Catalan spine-block account](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda) suggested searching for the n^(-3/2) scale via cyclic minima, without replacing the actual non-symmetric increments by a Dyck path.
- [October's two-orbit conditional tape/perpetuity analysis](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba) treats an archimedean debt driven by a marked stream. Here the debt is paid by exponential occupation at *all* bridge times, not the terminal multiplier, and its conditional bound is the new step.

Mark each letter by a row's set of bits if viewing the word inside a labeled arc cube. Rotation preserves clock and likelihood, but a choice of root changes the running minimum and the affine debt. This is an exact distinction between an unrooted word and a rooted observation; it is not an identification with the ordinary tournament isomorphism count. For the non-Erdős lane, the idea worth carrying is the three-block conditioning that separates endpoint mass from pathwise feasibility; it does not by itself supply a pointwise Pollock representation.

## Exact replay (JavaScript function body)

```js
let rotates=0,unitCases=0;
function testWord(a){
 const n=a.length,m=a.reduce((z,x)=>z+x,0);
 if(2n**BigInt(m)<6n**BigInt(n))return;
 let good=false;
 for(let j=0;j<n;j++){
  let sum=0,k=0;
  for(;k<n;k++){sum+=a[(j+k)%n];if(2n**BigInt(sum)<6n**BigInt(k+1))break;}
  if(k===n){good=true;break}
 }
 if(!good)throw Error("cycle rotation");rotates++;
}
function enumW(a,n){if(n===0){testWord(a);return;}for(const s of [2,3,4,5])enumW([...a,s],n-1);}
for(let n=1;n<=7;n++)enumW([],n);
for(let t=3;t<=42;t++){
 let mass=0n;
 function go(C,j,y,den){
  if(C>=t){mass+=3n**BigInt(t-j);return}
  for(const l of [2,3]){
   const z=(y<<BigInt(l-1))-den;if(z>0n)go(C+l,j+1,z,3n*den);
  }
 }
 go(0,0,1n,1n);
 const q=Math.floor(t/3);
 const target=t%3===0?4n*3n**BigInt(t-q-1):3n**BigInt(t-q);
 if(mass!==target)throw Error("unit-start boundary t="+t);
 unitCases++;
}
return {rotates,unitCases};
```
