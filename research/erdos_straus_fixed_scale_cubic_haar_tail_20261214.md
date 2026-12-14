# Sharp Haar tail for each fixed scale on the first nonordinary Pell rung

Fix numerator m≥4 and a positive scaling divisor g. For S running over positive multiples of g, consider the first nonordinary Pell rung, whose doubled residue is `−m g (m²S+1)²` modulo `D_S=mY_S−1`, where
```
Y_S=mS(m²S+1)(m²S+2).
```
Let E_g(K) be the event that a Haar-random unit of the profinite integers occupies at least one of these residue classes with Y_S>K. Then
```
Pr(E_g(K)) ~ C_(m,g)/(2 g m^(8/3)) · K^(−2/3),
C_(m,g) = product over primes ℓ not dividing mg
          of (1 + ρ_ℓ/[ℓ(ℓ−1)]),
ρ_ℓ = number of roots of R³−R−1 modulo ℓ.
```
This is a union **probability**, not just an expectation. It concerns a fixed gcd scale on a fixed rung and Haar units, not primes or existence in Erdős–Straus. The [Pell classification](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md) supplies the events. The [all-scales summability](https://github.com/eliottcassidy2000/math/blob/97753e287dbb4c4f710c622c9e604ab86ae44d88/research/erdos_straus_extra_double_classes_asymptotic_20261214.md) is a different statement.

## The cubic root mark controls overlap

Put R_S=m²S+1. Then D_S=R_S³−R_S−1. A unit in both events S and T requires the named residues to coincide modulo G=gcd(D_S,D_T), so R_S²=R_T² mod G: m and g are units mod each D. Each R satisfies R(R²−1)=1 mod G. Thus R²−1 is a unit, and the equality of squares implies R_S=R_T mod G. In particular G divides T−S. This is a compatibility witness, not an assumption of independent congruences.

For a compatible pair, intersection probability is 1/φ(lcm(D_S,D_T))=φ(G)/(φ(D_S)φ(D_T)), and otherwise zero. For S<T use φ(G)≤T−S<T. From the elementary estimate n/φ(n)≪_ε n^ε, the sum of all pairwise intersections with S,T≥X is O_(m,g,ε)(X^(−3+ε)), after adjusting ε. Indeed the summand is bounded by a constant times S^(−3+ε/2) T^(−2+ε/2), and sum T before S. Bonferroni now reduces the leading union probability to the sum of its marginal probabilities, with a power-saving error. The finite-family inequalities pass to the infinite tail by monotone convergence.

## Average totient weight on this cubic

Write S=g n and F(n)=D_(gn). Expand
```
F(n)/φ(F(n)) = sum over d|F(n) of μ²(d)/φ(d).
```
For squarefree d, the number of roots modulo d is multiplicative and bounded by 3^ω(d). For primes dividing mg there are no roots, since F(n) is −1 there; otherwise R=1+m²g n changes variables bijectively and gives ρ_ℓ. For n≤Z truncate the divisor sum at √Z. Its discarded tail is uniformly O(Z^(−1/4+o(1))), because it is at most
```
Z^(−1/4) · product over ℓ|F(n) of (1+√ℓ/(ℓ−1)).
```
The logarithm of the product is O(√log(2Z)): bound its terms by a constant times 1/√ℓ, use at most O(log(2Z)) distinct prime factors, and compare with the first that many positive integers. For d≤√Z replace the number of occurrences by Zρ(d)/d+O(ρ(d)). The elementary bounds 3^ω(d)≪_ε d^ε and d/φ(d)≪_ε d^ε make the total normalized discrepancy o(1), and ensure absolute convergence of the Euler product. Therefore the average of F(n)/φ(F(n)) tends to C_(m,g).

Since D_S~m⁶ S³, partial summation gives
```
sum over S≥X, g|S of 1/φ(D_S) ~ C_(m,g)/(2 g m⁶ X²).
```
Finally Y_S~m⁵S³, so X~(K/m⁵)^(1/3). Together with the pairwise intersection bound this proves the stated probability.

## Finite compatibility replay

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const out=[];
for(const m of [4,5,7])for(const g of [1,2,3]){
const V=[];
for(let n=1;n<=120;n++){const S=g*n,Q=m*m*S,R=Q+1,Y=m*S*R*(Q+2),D=m*Y-1,r=((-(m*g*R*R))%D+D)%D;
 if(gcd(r,D)!==1||D!==R**3-R-1)throw Error('row');
 V.push({S,D,r});}
let compatible=0,incompatible=0;
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){const a=V[i],b=V[j],z=gcd(a.D,b.D);
if((a.r-b.r)%z===0){compatible++;if((b.S-a.S)%z)throw Error('bad CRT');}else incompatible++;}
out.push({m,g,compatible,incompatible});
}
return out;
```
