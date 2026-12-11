# A tied Erdős #25 dilation cut has an irrational limiting optimizer

For the numerator-aware prime-denominator allocation with U={2,3,6}, there are two tied leading Hall cuts. The true bounded correction picks a **strict interior mixture**, not either cut. Let
    t*=1−3/√41,   b*=1+3/√41,   C*=2γ/3+(1/3)log(4/(√41+3)).
For primes p→∞ the best harmonic return is
    β*(U) = (2/3)log p + C* + [1−b*/4]/p + O(p^(−2))   if p≡1 mod 6,
    β*(U) = (2/3)log p + C* + [1−b*/12]/p + O(p^(−2))  if p≡5 mod 6.
The finite minimizers are exactly on the leading face for sufficiently large p and converge to dual weights (t*/2,b*/3,b*/6) at rate O(1/p). This extends [the fixed-numerator cut law](https://app.slack.com/archives/C0CR5PHT4LR/p1796968652759679?thread_ts=1796855245.499679) and [the general constant formula](riemann_erdos25_fixed_numerator_cut_constant_no_prime_race_20261211.md) to an explicit tied case with a genuine irrational mix. The prime classes agree at constant order but separate at order 1/p. This is about the grouped dilation bill, not the full Erdős #25 problem.

## The leading face and the limiting minimizer

Use [Shannon's dual](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c). Scale the three probabilities by their numerators, calling their transformed coordinates a,b,c. The constraint is 3a+2b+c=6. For z=1,…,p−1, the denominator in the term for numerator u can be written z+k_u p, where k_u∈[0,u−1] and u divides z+k_u p. Thus the term at z is the maximum of a/(z+k_2 p), b/(z+k_3 p), c/(z+k_6 p), plus a separate 1/p for the zero target outside the sum.

The coefficient of log p is A=(max(a,b,c)+2a+b)/6 by the six residue classes. Since
    A−2/3 = (3 max(a,b,c)−b−2c)/18,
its minimum is 2/3 and the entire minimizing face is (a,b,c)=(t,2−t,2−t), 0≤t≤1. Its endpoints correspond to {3,6} and {2,3,6}. On the face the term for numerator 6 is dominated by the term for 3: k_6 is congruent to k_3 mod 3 and at least k_3, and their transformed amplitudes agree.

For clarity, the bounded correction can be obtained directly by residue sums. In a residue class modulo six write x=z/p and subtract m/x from max_u a_u/(x+k_u), where m=max_(k_u=0) a_u (zero if empty). The remainder is bounded uniformly on the compact probability simplex because any wrapped contribution is bounded. On intervals x≥ε it is uniformly Lipschitz, and the discarded [0,ε] part has uniformly small integral and sum. Summing m/z gives log p·A plus the progression harmonic constants; the bounded remainders give the corresponding integrals. This gives a uniform expansion to o(1) along each prime class. On the face its constant correction B(t) is convex, being a uniform limit of convex finite objectives after subtracting the common logarithm.

Restrict now to 1/2<t<2/3 and set b=2−t. Residues divisible by 3 always use numerator 3. Among odd residues not divisible by 3, numerator 3 wins on both: their k_3 values are 1 and 2, and b/(x+2)>t/(x+1) throughout the interval. Among even residues not divisible by 3, the k_3=2 class always uses numerator 2, while the k_3=1 class switches at L=t/(2−2t). This gives
    B(t) = 2γ/3−log(3)/3 + (t/3)log(3/2) + I(t)/6,
    I(t) = ∫_L^1 [(2−t)/(x+1)−t/x] dx.
Here the harmonic constants of the classes divisible by 3 and the even classes not divisible by 3 are respectively (γ−log 3)/3 and (γ−log 2)/2−(γ−log 6)/6. The odd wrap integrals together contribute b log(3)/6. Reflection of the residue classes interchanges the two prime phases without changing B.

The derivative vanishes exactly when L(1+L)=8/9 and is strictly increasing near that point. This gives L=(√41−3)/6 and t=t*. It is the unique global minimum by convexity; in particular neither Hall-cut endpoint attains it. Writing I(t)=2log(2/(1+L))+t log(L(1+L)/2) and using the zero derivative gives the stated C*.

## Exact finite face and the 1/p race

By compactness and the uniform leading and bounded expansions, all finite dual minimizers approach (t*,b*,b*). In a small neighborhood there, all three amplitudes are bounded away from zero. For any residue carrying an unwrapped branch the wrapped residual vanishes uniformly near x=0; the other residues have no singular term at all. Consequently the finite objective minus log p·A is uniformly Lipschitz in this neighborhood. Project (a,b,c) to (a,2−a,2−a); its distance is O(A−2/3) by the displayed formula for A−2/3 and normalization. The leading improvement wins against the bounded Lipschitz loss when p is large. Thus the finite optimum is exactly on the face.

For an explicit finite decoder, put E={even z<p with k_3(z)=1}. In the indicated interval the objective is a linear function plus Σ_(z∈E)[(2−t)/(z+p)−t/z]_+. Its interior breakpoints are t=2z/(p+2z); a one-sided slope crosses zero as these are removed in order, giving the exact minimizer (or interval in case of a zero slope). This is the algorithm used in the replay.

For the first residue correction, in class c mod 6 write c′∈{1,…,6} for its first positive representative, and δ∈{1,…,6} for the distance from p to its last covered integer. The coefficient at order 1/p contributed by that class is
    (1/2−δ/6)[m+f(1)] + (1/2−c′/6) f(0),
where f(x)=max_u a_u/(x+k_u)−m/x is the regular remainder. The first endpoint weight comes both from the harmonic progression sum and from the ordinary trapezoid sum for f. The error is O(p^(−2)) uniformly near t*, since f is continuous and piecewise smooth, with one bounded derivative jump at the switching point. This is also enough to tolerate the finite optimizer moving off t*.

The nonzero data are simple: in classes divisible by 3, m+f(1)=b and f(0)=0. In even classes not divisible by 3, m+f(1) is b/2 for k_3=1 and t for k_3=2, with f(0)=0. In the odd classes for k_3=1,2, respectively, f(0)=b/k_3 and m+f(1)=b/(1+k_3). Inserting these in the endpoint formula gives −b/4 when p≡1 and −b/12 when p≡5. The independent zero target adds 1 in both classes. Finally B has strictly positive second derivative near t*, and the residue coefficients are Lipschitz there. Comparing the expansion at the actual minimizing t and at t* gives |t−t*|=O(1/p), and changes the displayed objective only by O(p^(−2)). This proves both corrections and the parameter convergence rate.

Numeric replay of the one-breakpoint optimizer and of the scaled error at eight primes in both classes, from 1,009 to 1,000,037. The residue coefficients and constant themselves are proved above, not inferred from these numbers.

<details><summary>Node.js replay</summary>

```js
const assert=require("node:assert/strict");
const t0=1-3/Math.sqrt(41), b0=2-t0, gamma=.5772156649015328606;
const K=2*gamma/3+Math.log(4/(Math.sqrt(41)+3))/3;
function work(p){
 let hp=0,he=0,ho=0;const E=[];
 for(let z=1;z<p;z++){
  const k=[0,1,2].find(k=>(z+k*p)%3===0);
  if(!k)hp+=1/z;
  else if(z%2)ho+=1/(z+k*p);
  else{he+=1/z;if(k===1)E.push(z);}
 }
 let slope=he-hp-ho-E.reduce((a,z)=>a+1/z+1/(z+p),0),t;
 for(const z of E){slope+=1/z+1/(z+p);if(slope>=0){t=2*z/(p+2*z);break;}}
 assert.ok(.5<t&&t<2/3);
 let value=1/p+(2-t)*(hp+ho)+t*he;
 for(const z of E)value+=Math.max(0,(2-t)/(z+p)-t/z);
 const rho=p%6, expected=1-b0/(rho===1?4:12), scaled=p*(value-2*Math.log(p)/3-K);
 assert.ok(Math.abs(t-t0)<30/p);
 assert.ok(Math.abs(scaled-expected)<30/p);
 return {p,t,scaled,expected};
}
console.log([1009,1013,10009,10007,100003,100019,1000033,1000037].map(work));
```
</details>
