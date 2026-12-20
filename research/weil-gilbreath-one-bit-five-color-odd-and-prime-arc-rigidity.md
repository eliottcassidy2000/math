# Optimal one-bit reads on prime sum-zero rings: odd five and eventual arc rigidity

[Neményi's one-bit bound](https://github.com/eliottcassidy2000/math/blob/9a54f87a1cbfc76d215283e5ccf35bd829bd21c1/research/nemenyi-gilbreath-holonomy-one-bit-sharp-decay.md) gives the sharp exponential rate on every odd prime palette and the exact five-color answer at even length. Here the odd five-color answer has a **minus sign**, and at sufficiently large length every fixed prime forces the same aligned-arc structure.

For F≥2 let V_F(p) be the largest total variation from independent marginals obtained by one local membership bit at each site, on uniform (x_i)∈F_p^F with Σx_i=0. Then

    V_F(5) = (2/5)^F [φ^F + (−1)^F φ^(−F)].

For every F≥2 the optimal tests, after independently complementing bits, use translates of the same pair {−a,a}, up to replacing a by −a, with their centers summing to zero. This is an exact finite-palette statement, not a prime-window model.

## Five colors: compare the two Fourier pairs, not only magnitudes

Up to complements every nonconstant test is a singleton or a pair. Put n equal to the number of pairs and center each test; each pair is {−1,1} or {−2,2}. Let j count the former. A singleton's normalized nonzero Fourier coefficient is 1/5 before translation. After removing 5^(−F), the two pairs of opposite frequency products are

    U=(−1)^(n−j) φ^(n−2j),   V=(−1)^j φ^(2j−n).

If s is the total translation, total variation divided by (2/5)^F is |U cos(2πs/5)+V cos(4πs/5)|. Constant tests give zero.

For n even the two signs agree. The absolute value is at most M+1/M where M=φ^|n−2j|, attained uniquely at s=0. It grows with |n−2j|. For n odd the signs are opposite. The two nonzero-cosine magnitudes are 1/(2φ) and φ/2; the three possible values under s=0, s=±1, s=±2 have maximum

    max(M−1/M, φ M/2 + 1/(2φ M)).

The functions increase for M≥φ, and the first strictly wins if M>φ². Thus n≥3 odd selects |n−2j|=n and s=0, giving φ^n−φ^(−n). For n=1 the best is 3/2, while n=0 gives 2. Over n≤F the largest is always at n=F for F≥2: the values for n≥2 strictly increase (the odd-to-even comparison is immediate; the even-to-odd difference for n odd is φ^(n−2)−φ^(2−n)>0). This proves both the formula and equality case. The exact numerator is the Lucas number.

## Fixed prime p≥5 and sufficiently many sites

Let m=(p−1)/2 and a_p be the largest absolute coefficient at a nonzero frequency, in the normalization of Neményi. Let η<1 be the largest ratio to a_p strictly below 1 among all subsets and frequencies (a finite set). By maximizing projection on the line of the Fourier sum, equality holds exactly for an arc of length m or m+1 in that frequency's cyclic order. Complement to size m. A set attaining equality at one frequency cannot attain it at a second frequency other than its negative: an m-term arc has exactly m−1 overlaps with its translate only at the two steps ±d of its own order. This follows by writing it as {0,…,m−1} with m<p/2; overlap at step t is max(0,m−||t||_p).

Work with (p−1)/2 pairs of conjugate frequencies. If every frequency pair has at least F/2 nonmaximal sites, the normalized Fourier sum divided by 2a_p^F is at most (p−1)η^(F/2)/2. Otherwise there is a unique frequency pair with more than F/2 maximal sites. Every other pair has fewer than F/2 maximal sites, hence contributes at most η^(F/2) in the same normalization. Unless the dominant pair is maximal at *every* site, the normalized bound is η+((p−3)/2)η^(F/2). In contrast, identical centered arcs have normalized discrepancy at least 1−((p−3)/2)η^F. For sufficiently large F this forces every optimal site to be an arc in the same order.

After a common dilation, independent complements and translations, these arcs are all a fixed length-m symmetric subset S₀ of F_p; the center exists because 2 is invertible. Its Fourier coefficients are real. The main frequency contribution for total translation s is the dominant real coefficient to power F times cos(2πs/p), in the conjugate-pair normalization. Any s≠0 loses at least 1−cos(π/p) in absolute main magnitude, and the other frequencies all have size O_p(η^F) in this normalization. For sufficiently large F, zero total translation is forced. Therefore the eventual exact value is

    V_F(p)=2^(F−1) | Σ_(k≠0) [p⁻¹ Σ_(x∈S₀) exp(2πikx/p)]^F |.

The inequalities above also give a finite explicit stopping test in terms of η, without asserting the shortest possible onset length.

The [Fibonacci divisor clock](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) keeps the two conjugate Fibonacci eigenvalues rather than just the expanding one; the [refining-grid phase result](https://github.com/eliottcassidy2000/math/blob/3e7adfadb2e69f9b58f97b7313bfeb336986b48d/research/weil-erdos935-refining-grid-sharp-persistent-phase.md) separates the common grid from its optimal translation; the [parabolic zero-carry comparison](https://github.com/eliottcassidy2000/math/blob/549f0f65451ec4d886b21e4a8653c2fb0dc3b6ed/research/gilbreath-parabola-zero-carry-long-lag-curvature.md) explains why retaining the signed Fourier contributions can distinguish readouts with the same dominant magnitude. Those are structural parallels, not reductions to prime adjacency.

## Exact small replay

The vector v counts unnormalized sums of pair signs in F₅. Completing the remaining slots with singleton tests gives discrepancy numerator 5v(s)−2^n over 5^F. The code checks all possible number/type/translation combinations through F=23; the analytic proof has no length cutoff.

```js
function replay(){
let strongest=[];
for(let F=2;F<=23;F++){
 let best=-1n,patterns=[];
 for(let n=0;n<=F;n++)for(let a=0;a<=n;a++)for(let s=0;s<5;s++){
  let v=[1n,0n,0n,0n,0n];
  for(let i=0;i<n;i++){const d=i<a?1:2;v=v.map((_,j)=>v[(j+d)%5]+v[(j+5-d)%5]);}
  const raw=5n*v[s]-2n**BigInt(n),abs=raw<0n?-raw:raw;
  if(abs>best){best=abs;patterns=[[n,a,s]];}else if(abs===best)patterns.push([n,a,s]);
 }
 let a=2n,b=1n;for(let i=0;i<F;i++)[a,b]=[b,a+b];
 if(best!==2n*a||patterns.length!==2||patterns.some(([n,j,s])=>n!==F||!(j===0||j===F)||s!==0))throw Error(JSON.stringify([F,patterns]));
 strongest.push(String(best/2n));
}
return strongest;
}
replay();
```
