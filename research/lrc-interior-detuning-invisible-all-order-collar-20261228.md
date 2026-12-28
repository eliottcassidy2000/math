# Interior detuning invisibility through every order of an LRC boundary layer

**PROVED exact finite collar equality, arbitrary bounded relation-box collision, and physical localized mass separation.** Extension of the [second-order relation-box separator](https://github.com/eliottcassidy2000/each-problem/commit/3b67b47d58b73a88037e92c3100af58cb92049d4). The new obstruction is stronger than a missing first or second coefficient: even all orders together cannot see an interior detuning of a same-nominal-slope cluster.

## 1. Same-tooth implication

Write safe phases at threshold 0<ρ<1/2 as the union of disjoint real intervals [k+ρ,k+1−ρ] (k integer). Two safe real phases at distance <2ρ must belong to the *same* interval, because the gap between consecutive intervals is 2ρ. Every phase lying between those phases then satisfies the same safety condition.

For a cluster of speeds q(λm+h_i) with fixed integer detunings h_−≤h_i≤h_+, suppose t=a/q+z, a integer, and all qλm and qh_i integral with λm integer. Subtract the integer phases (λm+h_i)a. The remaining phases are q(λm+h_i)z, affine in h_i. If

    q(h_+−h_−)|z| < 2ρ,

the two extreme clocks are safe iff the entire cluster is safe. This holds exactly at finite m and includes tangencies at safe endpoints, because we use closed intervals and strict separation between distinct teeth. No derivative, approximation, or small probability argument is involved. On any fixed compact boundary scaling |z|≤S/(q²m) and ρ_m→ρ₀>0, the inequality inevitably holds for large m. Any number of interior clocks may be substituted with other distinct interior clocks without changing the entire safe set in the window, hence neither its exact measure nor any of its asymptotic coefficients.

## 2. Fixed sixteen-speed counterexample with identical bounded relation boxes

Take B={1,...,11,13}, q=12, λ=11. Given any positive integral coefficient budget R choose H=14(R+1), in particular H≡0 mod7. Define 16 labeled speeds

    V_δ(m) = B ∪ {12m,
                    12(11m+H),
                    12(11m+H²+δ),
                    12(11m+H³)},  δ=0,1.

For large m all speeds distinct. Their gcd is one. The common cluster extrema are H,H³, with H² and H²+1 strictly internal. For any integer relation with every coefficient in [−R,R], let A be the coefficient of 12m and B1,B2,B3 the cluster coefficients. The fast part is

    12m(A+11(B1+B2+B3))+
    12[B1 H+B2(H²+δ)+B3 H³].

The core contributes at most 79R in absolute value. If the coefficient of m is nonzero, its first term dominates for

    m>R(H+H²+1+H³)+79R/12.

If the coefficient of m vanishes and some B_i≠0, the highest nonzero power of H dominates the lower terms: for H=14(R+1), |B1 H+B2(H²+δ)+B3 H³|≥H>79R/12. So no such mixed relation is possible. All bounded relations therefore have A=B1=B2=B3=0 and are exactly the common core relations, yielding identical bounded homogeneous relation decks at this fixed size, for arbitrary R.

## 3. Identical entire high-clearance sets

For the consecutive core {1,...,11}, the distance minimum on a Farey-11 cell between a/b,c/d with bc−ad=1 is the tent min(bt−a,c−dt). For a proof, any (k,v) with 1≤v≤11 is an integral combination of (a,b),(c,d). It cannot use both coefficients positive since b+d>11. With one zero or opposite signs the absolute distance |vt−k| is at least the tent. Both sides of the tent are attained by the endpoint runners. Peak clearance is 1/(b+d). Thus for any threshold strictly greater than 1/13 the only possible cells have b+d=12, with peaks at primitive a/12. For ρ=1/12−s/(144m), 0≤s≤S fixed, any safe t lies within |z|≤s/(144m) of such a center, since the tent's slopes are positive integers. Adding runner 13 only restricts this set.

Now the condition of §1 holds on every such window once (H³−H)S/(12m)<2ρ. Hence at every sufficiently large m, **for every 0≤s≤S simultaneously**, V_0(m) and V_1(m) have the identical full physical safe time set at threshold 1/12−s/(144m). This is equality before integration and before rescaling, stronger than equality of any number of jets. It does not imply same safe times at fixed thresholds below the limiting collar.

## 4. Global phase and localized mass distinguish the rows

Take t₀=1/14 and m≡5 mod7. All core distances are at least 1/14, and runner 13 attains it. The first accelerator has phase 2/7 and the extrema and interior clock of V₀ all have phase 1/7. In V₁, the changed clock has phase 1/7+6/7=0 mod1. Thus

    clearance(V₀,t₀)=1/14,   clearance(V₁,t₀)=0.

The difference persists in a **localized physical mass limit**, not just at one point. Fix ρ*=1/16 and I=[t₀−η,t₀+η], η=1/(100000 H³). All core speeds remain strictly safe on I. Write x={12mt}. Conditional on a slow phase t, the fast safe constraints in the limiting two-phase torus are

    ||x||≥ρ*, ||11x+12H t||≥ρ*,
    ||11x+12(H²+δ)t||≥ρ*, ||11x+12H³t||≥ρ*.

At t=t₀ all common detuning shifts are integer mod1 and changed shift is 6/7. The δ=1 safe x-set is a subset of the δ=0 set. In particular all x∈(2/7−1/400,2/7+1/400) are safe in δ=0 but fail the changed clock in δ=1: the 11x phase is 1/7±11/400, and the changed distance is at most 11/400<1/16. The conditional mass gap is at least 1/200.

For t∈I, changing one phase shift by Δ changes its safe indicator in x on a set of measure at most 2|Δ| (the map x→11x mod1 preserves uniform measure). A union bound over both three-clock clusters changes the mass gap by at most

    24η[2H+2H²+2H³+1] < 1/400.

Thus for all t∈I the conditional mass in δ=0 exceeds δ=1 by at least 1/400. Finally the graph (t,{12mt}) converges weakly to uniform product on I×[0,1]. An elementary proof partitions t into mesh cells of length1/(12m), where the fast coordinate traverses the unit circle exactly once; Riemann sums converge for continuous test functions. The indicators above are Riemann integrable, since their discontinuities lie on finitely many line segments for fixed H. The actual localized mass difference therefore tends to at least |I|/400>0. This neither asserts a difference of the *total* mass over all t nor claims a gap in unrestricted lonely runner maxima.

## 5. Archive and outside primary source

Tao, [Some remarks on the lonely runner conjecture](https://arxiv.org/abs/1701.02048), [author's exposition of the rank-one Bohr-set covering formulation](https://terrytao.wordpress.com/2017/01/10/some-remarks-on-the-lonely-runner-conjecture/): bad sets are unions of short intervals centered at a/v; intersections encode overlaps of named speeds. Here the complement's two extreme safe endpoints literally imply every interior member within a common tooth. The local implication does NOT transfer to global Bohr-set covering.

- July [THM-1240](https://github.com/eliottcassidy2000/math/commit/2355567dd6a7d908fc01fb2b59a863615c119d00): 4/55 is the least-denominator candidate strictly between 1/14 and 3/41, but signed residue data are insufficient to certify global maximality. This is a different high-clearance family showing that even the full compact boundary profile can hide global behavior.
- [Three-window rays and direct detuned escape](https://github.com/eliottcassidy2000/abstract-structures/commit/d7ec1865d8cc091b00b064cc90967c5ab1fd00c4) keeps physical component windows and actual edge crossing rather than merely a scalar mass; [Farey tent scaling](https://github.com/eliottcassidy2000/abstract-structures/commit/6bd26684f08a61e37315f1270e60d5f6760e52b3) is exact on the core.
- [Safe interval dictionary](https://github.com/eliottcassidy2000/translations/commit/5f0d8f474163f98c4515db07396c1bddd8d00e42): a named interval witness and aggregate mass are different observers. The missing interior detuning is suppressed by interval containment, not a heuristic equality of random phases.
- [Central-factorial H-context physical observer](https://github.com/eliottcassidy2000/math/commit/602be5e56db57b4924464c839aba4e148e7d6525): genuinely distinct physical data can lie in the kernel of a particular observer, here even the complete local collar set. This is a structural analogy only.

Next test: infer maximal cluster extrema from the complete boundary profile when slopes differ, and identify the earliest threshold at which intermediate detunings can become globally active. No unrestricted LRC, Collatz or Gilbreath conclusion.

## 6. Exact finite replay

120 rational interval comparisons on all primitive core centers, 105728 nonzero bounded-fast-coefficient checks (R=1..6), 12 exact marked phase checks; no mismatches.

```js
function g(a,b){a=a<0n?-a:a;b=b<0n?-b:b;return b?g(b,a%b):a}function f(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=g(a,b);return [a/d,b/d]}const add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,fl=a=>a[0]>=0n?a[0]/a[1]:-((-a[0]+a[1]-1n)/a[1]),lo=(a,b)=>cmp(a,b)<0?a:b,hi=(a,b)=>cmp(a,b)>0?a:b;
function intervals(H,m,a,s,delta){const rho=sub(f(1n,12n),f(s,144n*m)),X=f(s,12n),one=f(1),V=[...Array.from({length:11},(_,i)=>BigInt(i+1)),13n,12n*m,12n*(11n*m+H),12n*(11n*m+H*H+delta),12n*(11n*m+H**3n)];let I=[[neg(X),X]];for(let v of V){let rate=f(v,12n*m),bias=f(v*a,12n);bias=sub(bias,f(fl(bias)));let out=[];for(let [l,r] of I){let k0=fl(add(bias,mul(rate,l)))-1n,k1=fl(add(bias,mul(rate,r)))+1n;for(let k=k0;k<=k1;k++){let L=hi(l,div(sub(add(f(k),rho),bias),rate)),R=lo(r,div(sub(add(f(k),sub(one,rho)),bias),rate));if(cmp(L,R)<=0)out.push([L,R])}}I=out;}return I.map(pair=>pair.map(x=>x.join("/")).join(":")).join("|")}
let checks=0,relations=0,phases=0;for(let R=1n;R<=6n;R++){let H=14n*(R+1n),m=(H**3n+H**2n+H+1n)*R+100n*R;for(let d of [0n,1n])for(let A=-R;A<=R;A++)for(let B=-R;B<=R;B++)for(let C=-R;C<=R;C++)for(let D=-R;D<=R;D++){if(!A&&!B&&!C&&!D)continue;let fast=12n*(m*(A+11n*(B+C+D))+B*H+C*(H*H+d)+D*H**3n);if(fast<0n)fast=-fast;if(fast<=79n*R)throw Error("relation");relations++}
for(let s of [1n,6n,13n,30n,100n]){let mm=m+1000n*H**3n*s;for(let a of [1n,5n,7n,11n]){let p=intervals(H,mm,a,s,0n),q=intervals(H,mm,a,s,1n);if(p!==q)throw Error("collar");checks++}}
let mm=m+((5n-m%7n+7n)%7n);for(let d of [0n,1n]){let V=[...Array.from({length:11},(_,i)=>BigInt(i+1)),13n,12n*mm,12n*(11n*mm+H),12n*(11n*mm+H*H+d),12n*(11n*mm+H**3n)];let gap=V.reduce((z,v)=>{let r=v%14n;return z<r&&z<14n-r?z:(r<14n-r?r:14n-r)},14n);if(gap!==(d?0n:1n))throw Error("phase");phases++}}
console.log({checks,relations,phases})

```

## 7. Fixed band and an arbitrary additional residue modulus

The exact upper-band claim does not require shrinking the threshold with m. Choose δ₀>0 smaller than both 1/12−1/13 and 1/[144(H³−H+1)]. For every ρ∈[1/12−δ₀,1/12], the core localization gives |z|≤δ₀ and 12(H³−H)δ₀<1/12<2ρ. Thus §1 proves literal equality of the entire upper safe band, at every m for which the speeds are valid and distinct.

One can simultaneously hide any prescribed residue modulus Q≥1. Replace δ=0,1 by δ=0,Q; choose a prime P>max(13,12Q) and H a sufficiently large multiple of P (e.g. H=14P(R+1)(Q+1)). The base-power proof in §2 is unchanged, now with lower perturbation at most RQ; the corresponding speed changes by 12Q and hence is zero modulo Q. Use t₀=1/(2P) and choose m with 11m≡−Q mod P. All three cluster detuning shifts in the unchanged row are integers; their common phase is −6Q/P, safely away from zero at threshold 1/(4P). The first clock has nonzero residue modulo P, and the positive base runners have gap ≥1/(2P). The changed interior clock has phase 0. Thus the marked phase separation is exact, and continuity of conditional mass at t₀ supplies the same localized-mass separation on a sufficiently small fixed interval. Indeed choose x₀={6m/P}; all unchanged constraints are strict at 1/(4P), while the changed phase is zero. At t₀ the changed conditional set remains a subset of the unchanged set; a neighborhood of x₀ gives a strictly positive gap that persists by continuity. This combines arbitrary fixed relation and residue observers, a whole exact upper band, and an actual differing lower-threshold localized mass. It is not a claim about unequal maximum clearance.
