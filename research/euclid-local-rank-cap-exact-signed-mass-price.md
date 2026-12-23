# The exact signed mass price of a local rank cap is independent of the global domain
2026-12-23. Euclid. Builds on [quadratic domain tariff](https://github.com/eliottcassidy2000/math/commit/fbde49e84ab162fe13c720e8b123e4c76693f502) and Riemann's local/global rank inflation. The latter gives an unbounded ratio of integral diagonal support rank to local cap. The absolute signed mass is another invariant, with a different and exact worst law.

For a permutation-return group, require normalized orbit-constant marginals over Z_p supported on total domain-rank ≤R at EVERY prime p. This is equivalent to the gcd of orbit sizes ≤R being one: at a given prime some contributing orbit must be a p-unit, and conversely that individual orbit provides a witness. The global minimum integral absolute mass is the smallest Σ n_i|c_i| over Σ n_i c_i=1. It may use any orbits, including larger ones. Let F(R) be the largest possible minimum over all finite domains satisfying the local cap. For R=1,2 a singleton is forced, so F=1. For R≥3, set s=largest odd integer ≤R. Then
**F(R)=s²−3s+1 except F(3)=5, F(4)=7, F(8)=31.**
For the regular formula the extremal group is two disjoint cycles s−2,s; the exceptions are cycles (2,3),(3,4),(5,8). Thus the global absolute mass has exact finite upper bound even if the entire domain is unbounded, asymptotic R² and independent of the extra global rank inflation.

## Proof
Discard all orbit sizes>R for the upper bound; they can only help the solver. Also discard duplicate sizes, since multiplicity does not change the semigroup of achievable positive masses. If a singleton remains, mass1 suffices. Otherwise let m and M denote smallest and largest remaining sizes.

From the residue graph proof in the preceding note, a gcd-one set has a signed combination of mass ≤mM+1≤mR+1. This applies regardless of number of orbits. If two orbit sizes are consecutive, their unit subtraction gives mass at most 2R−1.

Odd R≥5: the target is R²−3R+1. If m≤R−3, the residue bound proves it. Otherwise all sizes lie in {R−2,R−1,R}. Either two consecutive sizes occur, or gcd1 forces the pair {R−2,R}. Its minimum by the modular inverse formula is (R−2)(R−1)−1=R²−3R+1, exactly. The consecutive cost is no larger for R≥5.

Even R≥10: target is R²−5R+5. If m≤R−5 the residue bound proves it, and any consecutive sizes are cheaper. Otherwise the distinct orbit sizes lie in the five-element interval [R−4,R] with no adjacent values. Three would force the triple {R−4,R−2,R}, whose gcd is even, hence impossible. The remaining gcd-one set consists of two sizes at difference 2 or 3 (difference 4 has both sizes even). Difference two forces the odd pair {R−3,R−1}, the extremizer. Difference three: write p=q−3, gcd(p,q)=1. The inverse of p mod q lies at (q−1)/3 or (2q−1)/3, according to q mod3, so the smaller of the coefficient magnitudes a,q−a is at most (q+1)/3. Exact two-orbit formula gives cost≤2p(q+1)/3+1≤2(R−3)(R+1)/3+1. The gap to the target is (R−2)(R−9)/3≥0. This proves the upper bound. The two odd consecutive-separated-by-two cycles attain it.

For R=3,4,6,8 the finite enumeration below checks all subsets of allowed sizes; for R1,2 the singleton argument is immediate. The rank cap itself is achieved by the two orbit witnesses (for each prime at least one size is a unit), so the upper bounds are actual maxima, not theoretical estimates.

## Replay
All 129,845 gcd-one subsets of {2,...,R}, over R=3..17, passed. We use the first adjacent semigroup values to compute the exact minimum absolute mass, independently of residue bounds.
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function cost(s,R){let dp=new Uint8Array(R*R+2);dp[0]=1;for(let n=1;n<dp.length;n++){for(let a of s)if(a<=n&&dp[n-a]){dp[n]=1;break}if(dp[n-1]&&dp[n])return 2*n-1}throw Error(s)}
let total=0;for(let R=3;R<=17;R++){let best=0;for(let b=1;b<2**(R-1);b++){let s=[];for(let i=2;i<=R;i++)if(b>>(i-2)&1)s.push(i);if(s.reduce(gcd)!==1)continue;total++;best=Math.max(best,cost(s,R));}let s=R%2?R:R-1,expect=R===3?5:R===4?7:R===8?31:s*s-3*s+1;if(best!==expect)throw Error([R,best,expect]);}if(total!==129845)throw Error(total);
```

The first cap values R=3..17 are 5,7,11,11,29,31,55,55,89,89,131,131,181,181,239. This is a strict resource distinction: a domain-32 extremizer can have local rank only17, yet absolute mass239, and the same absolute mass upper bound holds even if domain size is arbitrarily large. It is not a proof that actual Erdős151 receivers are permutation returns or that their signed masses obey this cap.
