# Six tetrahedra with a mod-eight phase: a power-saving exceptional set

This follows the [finite six-term bridge and five-term repairs](../tetrahedral_six_prefix_five_repairs_20261204/README.md), the [eight-generator Bott obstruction](../fano_board_45bit_bott_moore_slots_20261204/README.md), and the [rational three-cycle](../minus7_5_minus1_cyclotomic_collatz_20261201/replay.js).

**Result.** For every ε>0, all but O_ε(X^(17/18+ε)) positive integers N≤X are sums of six positive tetrahedral numbers. This holds with a prescribed phase pattern: write a term as Θ(2x), where Θ(u)=(u³−u)/6. For even N we can prescribe all six half-indices x to be ±1 mod 8, and for odd N we can prescribe five of them to be ±1 mod 8 and the sixth to be 0 mod 8. A pattern is chosen once for each of the eight target residue classes. This is an exceptional-set theorem; it supplies no threshold above which the exception set is empty, and asserts no improved global bound. The analytic inputs are the classical cubic Weyl inequality and the Weil bound mod a prime; the moment and prime-power estimates needed here are proved below.

## 1. Where 7 and 1 actually enter

For the centered variable u itself, Θ(8k±1)=8 k(32k²±12k+1)/3. Those two phases alone can only make targets 0 mod 8. In the old cycle (-7,5,-1), the residues are (1,5,7), and Θ on them gives (-56,20,0). Thus the middle point does not belong to the same two-phase selector. The mod-eight restriction below is instead on the half-index x of the even-centered family. This is a congruence periodicity, not a consequence of Bott's theorem about Clifford modules.

Put f(x)=4x³−x so Θ(2x)=f(x)/3. For c∈{-1,0,1}, set x=8y+c with y≥1. Then
```
G_c(y) = (f(8y+c)-f(c))/8
       = 256y³+96c y²+(12c²−1)y.
```
Choose c_1,...,c_6 to sum to N mod 8, using six signs for even residues or five signs and a zero for odd residues. Both signs can be used in all eight cases: take sign sums 0,1,2,3,4,-3,-2,-1 for classes 0 through 7, with a zero inserted in odd classes. Because f(c)=3c on these three labels, the target
```
M = (3N − sum_i f(c_i))/8
```
is integral and divisible by 3. All y_i≥1 give positive terms. The problem is exactly sum_i G_(c_i)(y_i)=M.

The same reasoning works for any **fixed dyadic modulus** in place of 8 and any compatible fixed half-index phases. The leading coefficient then changes by a fixed factor, the odd-prime changes of variables remain invertible, and the scaled derivative at 2 remains odd. The constants may depend on that modulus; this does not justify a modulus growing with N.

## 2. Singular series, including a uniform lower bound

Let e(z)=exp(2πiz), and C_c(q,a)=sum_{y mod q} e(a G_c(y)/q) for gcd(a,q)=1. At 2 or 3 the derivative G_c'(y)=12(8y+c)²−1 is a unit, so C_c(p^l,a)=0 for l≥2 by summing over last digits. At 2 the map mod 2 is a permutation, and at 3 it is identically zero mod 3; thus the local densities at 2 and 3 for this equation are respectively 1 and 3 when 3|M. 

For p≥5 the Weil bound gives |C_c(p,a)|≤2√p. At higher powers the stationary roots are simple: G_c''=192(8y+c) is nonzero at a root of the derivative modulo p. For l=2k, group variables by y mod p^k; summing the remaining digits forces G_c'(y)=0 mod p^k and there are at most two such classes. For l=2k+1 with k≥1, group by y mod p^(k+1) and first sum the last k digits. For each stationary class r mod p^k the remaining digit gives a quadratic Gauss sum of modulus √p by the quadratic Taylor expansion at r. Consequently |C_c(p^l,a)|≤2p^(l/2) for all p≥5. Multiplicativity gives C_c(q,a)≪_ε q^(1/2+ε). For the singular series (product of six normalized sums, summed over reduced a and q, with phase e(-aM/q)), the q-th coefficient is O_ε(q^(-2+ε)), so the series converges absolutely with a power-saving tail and factors as the product of local densities.

At p≥5, fix the sixth variable at a nonsingular residue. Each of the other five cubic images has at least ceil(p/3) points. Cauchy–Davenport implies their five-fold sumset covers the field, since 5 ceil(p/3)−4≥p. Every M therefore has a nonsingular solution, giving local density at least p^(-5) by Hensel lifting. For large p the single-modulus solution count is p^5+O(p³) uniformly in M by the same six Weil estimates; at most 2^6 solutions are singular. The local density is thus at least 1−O(p^(-2)) from nonsingular solutions alone. Combining the convergent product of large-prime bounds with the positive finite-prime bounds shows that the full singular series is bounded below by a fixed positive constant for every M≡0 mod3 and every selected phase pattern. In particular a missing target is not explained by a congruence condition.

## 3. A mean-square saving, not a pointwise bound

For X<N≤2X take P=floor(X^(1/3)), Q=P^(1/6). Write S_c(α)=sum_{1≤y≤P}e(αG_c(y)). The representation count is the coefficient at M of the product of the six sums. Major arcs are neighborhoods |α−a/q|≤Q/P³ around reduced a/q with q≤Q (modulo one). These are disjoint for large P. Splitting into progressions and summing by parts gives
```
S_c(a/q+β) = q^(-1) C_c(q,a) ∫₀ᴾ e(256β t³)dt + O(Q²).
```
Indeed the Riemann-sum error before dropping the lower-degree terms is O(q(1+|β|P³)); dropping those terms in the integral adds O(|β|P³) for fixed c. The total major-arc length is O(Q³/P³). Replacing all six sums therefore costs O(P²Q⁵)=o(P³). Extending the singular series costs O_ε(P³Q^(-1+ε)) by §2. Extending the singular integral costs O(P³/Q), since its one-variable integral divided by P decays as (1+P³|β|)^(-1/3). 

The resulting real density is P³ times the convolution of six pushforward measures of 256t³ on t∈[0,1], evaluated at M/P³; that argument is in a compact subinterval of (0,6·256), close to [3/8,3/4]. Restrict the first five real variables to small neighborhoods of (M/(6·256P³))^(1/3) and solve for the sixth to get a uniform positive lower bound (the Jacobian is separated from zero on these neighborhoods). The major arcs contribute ≥cP³ uniformly for all sufficiently large X.

For the minor arcs the [classical cubic Weyl inequality](https://matwbn.icm.edu.pl/ksiazki/aa/aa6/aa6410.pdf) gives sup |S_c|≪_ε P^(1+ε)Q^(-1/4). To apply it, approximate the leading phase 256α by Dirichlet with denominator ≤P³/Q. If that denominator is at most Q/256, α lies on a major arc after reduction; otherwise all three terms in the Weyl parenthesis are O(1/Q).

Here the eighth-moment estimate does not assume a monomial. First, the number of pairs with nonzero G_c(x)−G_c(y)=m is O_ε(P^ε): x−y divides m, and for each nonzero difference the other variable satisfies a quadratic with nonzero leading term. The zero value has only P pairs, since the polynomial is increasing on the positive range. Hence ∫|S_c|⁴≪_ε P^(2+ε). For the eighth moment, apply Cauchy to the first differenced expression for |S_c|² and expand the resulting square. This bounds |S_c|⁴ by O(P³) plus O(P) times the sum of second-difference exponentials with both shifts h,k nonzero. For any fixed **nonzero** frequency m, the second difference has the shape hk(6·256x+3·256(h+k)+2·96c). Thus h,k divide m and x is determined, giving O_ε(P^ε) possibilities. Zero frequency has O(P²) possibilities. Integrate this inequality against |S_c|⁴. Its Fourier coefficients are nonnegative and sum to P⁴, while its constant coefficient is the fourth moment already bounded. This gives ∫|S_c|⁸≪_ε P^(5+ε).

Bound the squared modulus of the sixfold product on minor arcs by taking a supremum for two squared sums, and applying Hölder with the four eighth moments to the rest. Bessel then bounds the sum of squared absolute minor coefficients by O_ε(P^(9+ε)/Q). Each exceptional target must have minor coefficient of absolute size at least cP³. The number of such distinct M in this residue family is thus O_ε(P^(3+ε)/Q)=O_ε(X^(17/18+ε)). Sum the eight phase classes and dyadic X intervals.

This is the point where the route stops short of the proposed eventual theorem. Positivity of each local density and each real density is certified; a mean-square bound still allows isolated minor-arc cancellation. Proving that no such cancellations leave unrepresented targets requires an additional pointwise estimate or a separate repair for the exceptions. An argument that only chooses a phase or a power of two cannot substitute for that step.

## Small arithmetic replay

This checks the first prime-field image controls and the exact two-adic permutation through 8192. The proof works at all levels; the check is not an asymptotic test.

```js

const phases=r=>{const zero=r&1,k=6-zero;let m=0;while(((k-2*m-r)&7)!==0)m++;return [...Array(k-m).fill(1),...Array(m).fill(-1),...Array(zero).fill(0)];};
const par=(n,m)=>((n%m)+m)%m, f=x=>4*x*x*x-x, F=(x,c)=>(f(8*x+c)-f(c))/8;
const N=[2,3,5,7,11,13,17,19,23,31,41,61,127];
const checks=[];
for(let p of N){let C=new Set([0]);for(let c of phases(1).slice(0,5)){let A=[];for(let x=0;x<p;x++) A.push(par(F(x,c),p));
let D=new Set;for(let v of C)for(let u of A)D.add((v+u)%p);C=D;
}if(C.size!==(p===3?1:p))throw Error(p);checks.push([p,C.size]);}
for(let k=1;k<=13;k++)for(let c of [-1,0,1]){const q=1<<k,A=new Set();for(let i=0;i<q;i++)A.add(par(F(i,c),q));if(A.size!==q)throw Error([c,k]);}
console.log({phases:Array.from({length:8},(_,r)=>phases(r)),checks,dyadicThrough:8192,clock:[-7,5,-1].map(u=>[u,par(u,8),(u**3-u)/6])})
```
