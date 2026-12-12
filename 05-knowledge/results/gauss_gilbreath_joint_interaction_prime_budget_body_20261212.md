# The joint prime-budget body of hidden Gilbreath interactions

[Hadamard's joint local tuning](https://github.com/eliottcassidy2000/math/commit/31822b56516424ad59181e3de6fe906c1f894c9d), [Euler's top-degree budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797062893837079), and [Littlewood's quartic-face stability](https://github.com/eliottcassidy2000/math/commit/b6a0c0a2176354a74618d3b1f35a9c956725576c) give separate cuts. Here are the **full joint scaled limit**, an **exact single-prime finite nonconvex face**, and an **explicit cube-root interaction tradeoff** for four switches. Nothing here asserts that an admissible tuple occurs in the primes, or that Gilbreath is proved.

## 1. The finite product at prime places

Take a fixed universally admissible bank of k invisible binary switches, with one of two distinct optional sites chosen in each and at least one fixed common site. Every assignment has n selected sites. All potential base sites are distinct as integers. Add r≥2 distinct shared far sites to the right, neutralized at primes ≤P by making them coincide modulo each such prime with a fixed common site. Take P larger than the base diameter and n+r. For a spin vector x in {−1,+1}^k let F(x) be the log singular series after adding the far sites minus its old log. Its coefficient at I is the Walsh coefficient F̂_I=2^(−k)∑_x F(x)∏_(i∈I)x_i. The nonconstant contribution at a prime p is the log of p minus the occupied-residue count; the density denominators contribute only a branch-independent constant.

For p>P all potential base sites are distinct mod p. Each active bit is hit at just one of its two sites by at least one far residue. Hitting both alternative sites on one bit adds a branch-independent residue, so it is no longer active. The local log, up to a constant, is represented by

    log(p−n−c−s + sum_(i in S)(1+σᵢ xᵢ)/2),

where S is the active set, s=|S|≤r, σ gives the preferred marked sites, and 0≤c≤r−s is an integer. Conversely every listed state is realized modulo p: use one far site per hit, c fresh distinct residues, and park the rest at the fixed common site. Parking may identify residues, not the actual far integers. Every finite set of choices is realizable by CRT with distinct ordered far integers and with small-prime neutralization. No primes above P can saturate the augmented tuple because the number of selected sites is n+r<p.

For degree j≥2 the local coefficient is zero unless I⊂S and its absolute size is O_(k,r)(p^(−j)). Uniformly in the state, expansion of the log gives

    F̂_(I,p) = [(-1)^(j−1)(j−1)! / 2^j] · p^(−j) · prod_(i in I) σᵢ
                + O_(k,r)(p^(−j−1))       (I⊂S).

One may prove the remainder directly by summing the Taylor series: degree less than j has zero Walsh projection onto I; in degree j only the j! permutations taking each named spin once survive. The series over primes is absolutely and uniformly convergent for j≥2. It follows that the closure of this projected attainable set at fixed P is precisely the infinite Minkowski sum of the finite local menus. The upper inclusion uses compactness of the product and uniform tails, and the lower inclusion uses arbitrarily long finite CRT prescriptions. Appending the same sites to each branch leaves the already-guarded difference tail unchanged.

Linear biases do not restrict this closure. Truncate any chosen higher-degree prescription, then use disjoint late prime streams with one active bit and the appropriate sign. The O(1/p) one-bit amplitudes have a divergent sum and tend to zero, while these one-bit prescriptions generate no higher interactions. To control the residual linear error, neutralize every unused prime through Y and take the far integers bounded by O_(k,r)(∏_(p≤Y)p) via CRT. Outside Y an active bit requires a prime divisor of one of finitely many nonzero differences between a far integer and a base optional site. Each such difference has logarithm O(Y) by Chebyshev, hence its prime divisors larger than Y have total reciprocal mass O(1/log Y). Thus the errors vanish along the support approximation. The claim concerns closure, not a fixed height bound.

## 2. All interactions at once, with an explicit support function

Scale the coefficients separately by degree. For |I|=j≥2 use

    C_I(P) = [(-1)^(j−1) 2^j/(j−1)!] · P^(j−1) log P · F̂_I.

The compact reachable closures converge in Hausdorff distance as P→∞ to a convex body K_(k,r). For any real test vector v indexed by 2≤|I|≤min(k,r), its support function is

    h(v) = integral from 1 to ∞ of
            max_(S subset [k], |S|≤r ; σ in {±1}^S)
            [ sum_(I subset S, |I|≥2) v_I · prod_(i in I)σᵢ / t^|I| ] dt.

In this maximum one can always take |S|=min(k,r): extend a smaller S, average over the added check signs, and the expected extra terms are zero.

Here is why convexification is legitimate only in the limit. After scaling, every prime contributes a vector of diameter O_(k,r)(log P/P). In a finite sum of local convex hulls, represent the prescribed vector by weights in each local simplex. An extreme point of the feasible weight polytope has at most d fractional menus, where d is the dimension of the coefficient vector. Indeed there is one normalization per menu and only d other linear equalities; a positive support with more than that many weights admits a nonzero feasible direction. Rounding those menus changes the vector by O_(k,r)(d log P/P). Truncate the uniformly summable tails and pass to the closure to obtain the same bound for the infinite sum. This is the elementary finite-dimensional rounding behind the Shapley–Folkman theorem. In particular the unscaled finite graph is not being assumed convex.

The local Taylor remainders total o(1) at the chosen scales. For the convexified sum, independence of prime menus makes the support equal to the sum of the local maxima; after Taylor expansion each term has prefactor log P/P and t=p/P. The prime number theorem sends this discrete measure to Lebesgue measure on compact t-intervals. The omitted large-t tail is O(1/t) uniformly for bounded v by degree ≥2 and the prime number theorem. This proves the formula and Hausdorff convergence (use a finite net of the unit dual sphere and uniform boundedness). A single-degree projection reproduces the expected top-degree ℓ¹ budget and normalization, with radius 1/(r−1) if r≤k.

For exactly three switches and three far sites, the limit in normalized sign conventions is a **pair tetrahedron × the interval [−1/2,1/2]**. The pair signs have product +1, and the cubic sign is independent of the pair signs because a global flip of all three σ preserves pair signs and reverses the cubic. Thus this is the whole joint scaled region, not just the pair section at the saturated face.

For exactly four switches and four far sites put Q=C_{1234} and S₂=∑_(i<j)C_{ij}. The exact two-dimensional limit is

    −1/3 ≤ Q ≤ 1/3,
    −2 ((1+3Q)/2)^(1/3) ≤ S₂ ≤ 6 ((1+3Q)/2)^(1/3).

At t=p/P the three vertex candidates before integration are (pair sum, quartic sign) = (−2,+1), (0,−1), (6,+1), with weights t^(−2) and t^(−4) on the two axes. This follows from the count of plus/minus spins. With Q fixed the positive-quartic selection has prescribed integral (Q+1/3)/2 against t^(−4)dt. To maximize its t^(−2) integral, use the **far** tail t≥T, because benefit per unit budget is t². Equivalently, subtract the cut threshold T² from the benefit ratio: no alternative selection of equal quartic mass can improve it. The prescribed mass is 1/(3T³), and pair payoff 6/T (or −2/T at the minimum). Convex mixtures fill the stated interval. Positive quartic in the original log has the opposite sign convention, so the vanishing common pair sum at Q=−1/3 is compatible with the known saturated cancellation.

### The exact section between the top term and any one lower degree

For exactly r switches and r far sites, fix any lower degree 2≤s<r. Write Q=C_[r], a=(1+(r−1)Q)/2 and θ=(s−1)/(r−1). Let P_±^(s) be the convex hull of the vectors (∏_(i∈I)σᵢ)_(|I|=s) over spin choices with full product ±1. The entire slice at Q, projected to degree s, is

    (s−1) C^(s) ∈ union over 1−(1−a)^θ ≤ α ≤ a^θ of
                   [ α P_+^(s) + (1−α) P_−^(s) ].

To justify this representation directly, take measurable convex combinations of the finite menu over t≥1 and integrate. Their closed image has exactly the support integral of Section 2: select a pointwise maximizing finite menu for each test, with a fixed index tie-break. Its image is closed, for instance by weak compactness of the simplex-valued weight functions against the finitely many integrable kernels; equivalently approximate with finite interval step menus and take closures. As in Section 2, restricting to exactly r hits does not change the support. The total normalized t^(−r) mass of the positive-parity menu is a. Its normalized t^(−s) mass α is largest by taking the far tail and smallest by taking the near initial interval, by the monotone ratio t^(r−s). Those endpoints give the two displayed powers. Convex mixing gives every intermediate α. Conditional on the two parity choices, the integrated degree-s vectors are precisely points in the respective sign polytopes: containment follows by averaging, and constant convex combinations on each selected part give the reverse. This sharp section works in every arity, not just at saturation. The r=4 cube-root formula above is its pair-sum projection, and for odd r and even s both polytopes coincide, giving a product with the top interval.

## 3. A finite single-prime exposed gap, still present arbitrarily late

The three-switch/three-point case allows an exact test of the difference between finite and scaled geometry. Use unscaled sign-corrected pairs B_I=−F̂_I, and cubic A=F̂_123. At a prime let X=p−n−3 and f(h)=log(X+h). With all three switches hit the pair magnitude is b_p=−(Δ²f(0)+Δ²f(1))/8, and the cubic magnitude is a_p=Δ³f(0)/8>0. Both cubic signs are possible for **each** pair sign vector of even sign parity. Hitting only two switches and making the third point fresh gives the largest partial pair coefficient b_p+a_p=−Δ²f(0)/4. Having fewer distinct added residues only decreases the magnitude, since |Δ²log X| strictly decreases with X. A partial hit has no cubic coefficient.

For a pair test vector v write H=max_i|v_i| and G=max over the even-sign tetrahedron of ∑v_iε_i. The exact convex-hull support at that prime for test (v,t) is therefore

    max( (b_p+a_p) H,  b_p G + a_p |t| ).

This is a statement about local maximization, not independent attainability of every point at that prime. It makes explicit why a symmetric pair sum alone cannot distinguish cubic signs.

Choose any sufficiently late prime q in the bank and test with v=(1,η,0) on pairs (12,13,23), t=1/2, η=a_q/(2b_q). Then H=1 and G=1+η. Exactly at q the two relevant choices tie. For all other primes they do not: b_p/a_p is eventually strictly increasing by its convergent expansion X+3/2+O(1/X), with derivative 1+O(1/X²). Accordingly each other prime's cubic contribution on the maximizing face is forced to be either 0 or +a_p. At q it is one of those two values, and both occur. Their midpoint on that face is not in the attainable closure, because no other local menu choices can compensate a positive support loss. Thus finite nonconvexity persists for every sufficiently late cutoff, even though rounding shrinks it after normalization. This derives the full local support function underlying [Kaczynski's concurrent corrected full-versus-partial certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797063065847379) and [Euler's exact identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797063093107629). Their finite hole is the same one obtained here; the general scaled support body and the exact quartic envelope are separate conclusions.

## 4. The global height paid for a normalized interaction

The local prime body has an actual integral height scale. Let H be the maximum absolute size of the r far sites, keeping the base bank fixed. For j≥2, every nonzero local coefficient at p>P requires an active hit: p divides a nonzero difference between a far site and one of the 2k optional base sites. Therefore the total log-prime mass of primes that can contribute is at most O_(k,r)(log(H+2)), by summing the log of the prime factors of these finitely many differences. Multiplying p^(−j) by the normalization of Section 2 gives

    |C_I(P)| ≪_(k,r) log(H+2)/P

for every I of degree at least two, since p^(−j)/log p ≤ P^(−j)/log P. In particular exp(o(P)) height gives the zero interaction vector at these scales. This bound is on actual integers, not an extra restriction on the formal choices at each prime.

Conversely, for any prescribed point of the limiting body and any fixed tolerance ε>0, choose T≈C_(k,r)/ε and truncate the normalized prime contribution at p=TP. The tail is uniformly O_(k,r)(1/T). Round the truncated local menus as in Section 2, ignore linear biases for this claim, and realize the finite prescriptions plus the neutral primes by CRT. Ordered representatives of size O_(k,r)(∏_(p≤TP)p) give log H=O_(k,r)(TP), with uncontrolled high-order terms still within the chosen tolerance. Thus a nonzero normalized interaction has exponential height in P, and exponential height suffices to approximate every allowed vector to any fixed accuracy. The upper construction is for the projected interactions; demanding arbitrary one-bit biases simultaneously need not satisfy this particular fixed-height bound.

This is a finite arithmetic model of a distinction useful for gluing: local compatibility and a global existence statement do not by themselves account for the height of the glued object. Here the logarithm of an actual section's height is what purchases the controlled prime budget. It is not a definition of an absolute shtuka.

## Replay

The sign tables are exact; the supplementary local logarithmic support and tie comparisons use floating point, tested in well separated finite controls. The proof does not rely on numerical approximation.

```js

function pop(n){let s=0;while(n){n&=n-1;s++;}return s;}
function walsh(k,S,sign,c,p,n){
 const out=Array(1<<k).fill(0),sz=pop(S);
 for(let x=0;x<1<<k;x++){
  let h=sz-pop((x^sign)&S);
  const y=Math.log1p(h/(p-n-c-sz));
  for(let u=0;u<1<<k;u++)out[u]+=(pop(x&u)%2?-1:1)*y/(1<<k);
 }
 return out.map((v,u)=>pop(u)%2?v:-v);
}
let shapes3=new Set(),sum4=new Set();
for(let x=0;x<8;x++){
 let e=[3,5,6].map(u=>pop(x&u)%2?-1:1),c=pop(x)%2?-1:1;shapes3.add(e.join(",")+";"+c);
}
for(let x=0;x<16;x++){
 let u=0;for(let v=0;v<16;v++)if(pop(v)===2)u+=pop(x&v)%2?-1:1;
 sum4.add(u+","+(pop(x)%2?-1:1));
}
if(shapes3.size!==8||[...shapes3].some(q=>q.split(";")[0].split(",").reduce((x,y)=>x*Number(y),1)!==1))throw Error("tetrahedron");
if([...sum4].sort().join(";")!==["-2,1","0,-1","6,1"].sort().join(";"))throw Error("quartic table");
let pol=0,faces=0;
for(const p of [101,103,107,131,173,257,509,997]){
 const a=walsh(3,7,0,0,p,12)[7],b=walsh(3,7,0,0,p,12)[3];
 const cases=[];
 for(let S=0;S<8;S++){for(let x=0;x<8;x++)if(!(x&~S)){
   for(let c=0;c<=3-pop(S);c++)cases.push(walsh(3,S,x,c,p,12));
 }}
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)for(let l=-3;l<=3;l++)for(const t of [-2,0,2]){
  const H=Math.max(Math.abs(i),Math.abs(j),Math.abs(l));
  const G=Math.max(i+j+l,i-j-l,-i+j-l,-i-j+l);
  const got=Math.max(...cases.map(x=>i*x[3]+j*x[5]+l*x[6]+t*x[7]));
  if(Math.abs(got-Math.max((b+a)*H,b*G+Math.abs(t)*a))>1e-13)throw Error("support");
  pol++;
 }
 const eta=a/(2*b),best=Math.max(...cases.map(x=>x[3]+eta*x[5]+x[7]/2));
 const special=cases.filter(x=>Math.abs(x[3]+eta*x[5]+x[7]/2-best)<1e-14).map(x=>x[7]);
 if(Math.min(...special)<-1e-14||Math.abs(Math.max(...special)-a)>1e-14||special.some(x=>Math.min(Math.abs(x),Math.abs(x-a))>1e-14))throw Error("tied face");
 faces++;
}
console.log({exactTripleStates:shapes3.size,exactQuarticStates:[...sum4].sort(),supportComparisons:pol,tiedFaceChecks:faces});

```
