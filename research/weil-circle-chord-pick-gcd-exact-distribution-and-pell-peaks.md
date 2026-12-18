# The octant chord's Pick correction has a logarithmic mean and sharp Pell peaks

For integer R≥1 put S=floor(R/√2) and G(R)=gcd(R,S). For the chord from (R,0) to (S,S), the [exact Young-cap identity](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) says that the cap's lattice-minus-area discrepancy equals one eighth of Gauss's discrepancy, plus G(R)/2+1/8. This correction is not constant: its median-sized behavior, mean, and peaks live on three different scales.

For a uniformly sampled integer R≤X, as X grows:
- The limiting probability of G(R)=g is 1/(ζ(2)g²). In particular the chord is primitive with limiting frequency 6/π².
- The mean of G(R) is (3/π²) log X + O(log log X). Thus the extra chord correction over one eighth of the disk discrepancy has mean (3/(2π²)) log X + O(log log X). This does not estimate the disk discrepancy.
- G(R) < 2^(3/4)√R for each R, and the constant 2^(3/4) is exactly the limsup of G(R)/√R. A Pell subsequence attains it in the limit.

## Short interval rotation: the entire limiting law

Write α=1/√2. For d|R write R=dn. Then d|floor(α R) iff {α n}<1/d. Let A_d(X) count those radii up to X. Bounded partial quotients of α give
```
A_d(X) = X/d² + O(log(2X)).
```
For completeness, in a block of length a convergent denominator q, the points for rotation by α differ from the translated q-point rational grid by at most 1/q, so every interval count differs from its expected q times length by O(1). Greedily decomposing a prefix into convergent blocks uses O(log(2X)) blocks: denominators grow at least geometrically over two indices, and bounded partial quotients bound the multiplicity of each block. This bound is uniform for the shrinking interval [0,1/d) and for the starting phase.

A second bound controls the tail. For positive k the distance of αk to the nearest integer is at least 1/(4k), by factoring k²−2m² for that nearest integer m. Two hits among n≤X/d in the same interval [0,1/d) are therefore separated by more than d/4 in index, giving A_d(X) ≪ X/d²+1. Moreover a hit forces d<2^(3/4)√X from the Pell calculation below. On this support the extra 1 can be absorbed into O(X/d²). Möbius inversion now counts exact gcd g by Σ_m μ(m) A_(gm): substituting the first bound through O(√X/g), and extending the main term to infinity, gives
```
#{R≤X:G(R)=g} = X/(ζ(2)g²) + O(√X log(2X)/g)
```
for fixed g. This is a distribution over integer radii, not the [square-sum edges within a cap](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/research/heraclitus-chord-square-sum-gcd-limit-law.md), whose divisibility probabilities have a different law.

## The mean and the sharp Pell peaks

Since G=Σ_{d|G} φ(d), sum first over d≤D=√X/log X. The uniform discrepancy costs O(D² log X)=O(X/log X). The main term is X Σ_{d≤D}φ(d)/d²=(6/π²)X log D+O(X), using φ(d)/d=Σ_{m|d}μ(m)/m and the harmonic sum. The remaining d between D and 2^(3/4)√X cost O(X log log X), from the spacing bound A_d≪X/d². Hence the mean is (3/π²)log X+O(log log X), even though the primitive frequency stays positive.

For the pointwise bound, write R=dn and S=dm for any common divisor d; then δ=n/√2−m belongs to [0,1/d). As α is irrational it is positive. Also
```
1/δ = (√2 n + 2m)/(n²−2m²) < 2√2 n.
```
Thus d²<2√2 R. On the positive Pell solutions n²−2m²=1, take d=floor(1/δ) and R=dn. Then floor(R/√2)=dm, gcd(n,m)=1, and d/n→2√2. Therefore G(R)/√R→2^(3/4). This uses the same Pell mechanism as the archived primitive chord but at a **dilated** rung: for n=17,m=12 (the 144 drop), d=48, R=816, S=576, so this new chord has 48 boundary intervals instead of one.

The proof keeps three archive mechanisms separate: [the octant Pick normalization](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) supplies the coefficient of G, [the retained boundary mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) explains why primitive reduction loses it, and [square versus non-square shadow geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) keeps the factor from being confused with a tournament or an orbit count. The orbit estimate does not settle the Gauss circle problem.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function check(X){
 let n=0,sum=0,max=0,where=0;
 for(let R=1;R<=X;R++){
  const S=Math.floor(Math.sqrt(Math.floor(R*R/2))),g=gcd(R,S);
  if(g**4>=8*R*R)throw Error("strict peak");
  n+=g===1;sum+=g;if(g>max){max=g;where=R;}
 }
 return [n,sum,max,where].join();
}
if(check(144)!=="87,338,14,140"||check(1440)!=="875,4309,48,816")throw Error("replay");
```
