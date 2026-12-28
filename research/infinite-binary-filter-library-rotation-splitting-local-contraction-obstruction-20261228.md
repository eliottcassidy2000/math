# Infinite binary filter libraries exist, but sufficiently local rotation filters cannot contract physical height

The [finite bank factor-parity obstruction](https://github.com/eliottcassidy2000/math/commit/a33ec0862dee0e638621bbb3a2293095e6508d78) forces eventual periodicity after finitely many legal nonmonomial polynomial updates if their irreducible factor rank is bounded. The infinite-library question is different.

**Theorem (symbolic gate).** There is an explicit infinite sequence of distinct irreducible integer polynomials P_j with P_j(1)=1, each of just three terms, and an aperiodic binary tape a such that every consecutive output a^(j+1)=P_j(E)a^j remains binary and aperiodic. This does not supply contracting physical positive integer rails. In fact any fixed-width legal filter bank is finite even without a coefficient bound; and phase-local updates on finite interval tapes cannot give arbitrarily close physical multipliers, even allowing large integer coefficients.

## Local interval identity

Let β be irrational and let A be a nonempty proper finite union of disjoint half-open intervals on the circle, all components and gaps positive. Put a_n=1_A(-nβ). For any positive integer u, put s={uβ}. The forward shift E^u codes A+s. Choose s>0 smaller than one third of every current component and gap. The filter
\[
P_u(z)=1-z^u+z^{2u}
\]
acts on each interval [l,h) as the integer indicator
\[
1_{[l,h)}-1_{[l+s,h+s)}+1_{[l+2s,h+2s)}.
\]
This is exactly the indicator of the disjoint union [l,l+s), [l+2s,h), [h+s,h+2s), including half-open boundary convention. The original gaps exceed 3s, so adjacent old intervals do not interact. The resulting set has the same measure, exactly three times as many intervals, and every component/gap is at least s. Its coding is never eventually periodic: an eventual period L would, by density of the irrational rotation tail and continuity off the finite boundary, give translation invariance by Lβ of the finite interval set off its boundary. A finite nonempty set of cut endpoints cannot be invariant under this irrational translation.

## Explicit independent cyclotomic bank

Let A_0=[0,1/2), β=Σ_(m≥1)2^(−2^m), u_m=2^(2^m) for m=2,3,... . Irrationality is immediate from the binary expansion (infinitely many ones and unbounded zero runs). Its return s_m={u_m β} lies strictly between 2^(−2^m) and 2·2^(−2^m). Then 3s_2<1/2 and 3s_(m+1)<s_m for m≥2. Apply the local interval identity each time. All output tapes are aperiodic binary, and the interval count triples at each step.

Since u_m is a power of two, 1−z^(u_m)+z^(2u_m)=Φ_(6u_m)(z), a distinct irreducible cyclotomic polynomial. Indeed a root's u_m-th power is a primitive sixth root, forcing its order to be exactly 6u_m, and the degree is φ(6u_m)=2u_m. Thus the sequence has genuinely unbounded factor-signature rank; there is no evasion of the finite-bank theorem.

More generally for any irrational β, prescribe a different 2-adic valuation v for u at each step. The odd multiples of 2^vβ are dense mod one, so choose positive, arbitrarily small returns s. Every root of P_u has order of 2-adic valuation v+1 (its u-th power has order six), hence filters at distinct valuations have disjoint irreducible factor sets. The same infinite interval geometry works. This is compatible with the [archived mantissa rotation](https://github.com/eliottcassidy2000/math/commit/a92b26e073301e9095b98eee6feb92cd3b6aa8ab) and [Sturmian circle model](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd); neither supplies a physical integer orbit merely by giving a phase.

Seven-stage independent replay with β truncated through 2^(-1024), on the exact dyadic grid of denominator 2^1024, checks all strict margins, disjointness and total measure 1/2. Interval counts 3,9,27,81,243,729,2187; 6558 total boundary entries checked. The theorem uses the analytic tail inequalities, not the finite precision replay.

## Fixed span is a finite bank even without bounding coefficients beforehand

For a non-eventually-periodic binary tape, the collection of all length-(d+1) windows spans R^(d+1). Otherwise a nonzero linear dependence gives a recurrence; its last nonzero coefficient determines the next bit uniquely from finitely many preceding bits, giving a deterministic finite-state path and eventual periodicity. A legal polynomial Q of degree at most d therefore solves an invertible square 0/1 matrix of window rows against a 0/1 right-hand side. By Cramer's rule, integer coefficients have absolute value at most (d+1)^((d+1)/2) (Hadamard determinant bound, nonzero denominator integer). This bound is independent of the tape. Hence all such integer filters form one finite library. After stripping a leading monomial shift, the same holds for fixed polynomial span. The periodicity pullback lemma in the finite-bank theorem ensures all intermediary tapes of an aperiodic chain remain aperiodic, so bounded span alone cannot sustain indefinite updates.

## Physical obstruction: localized integer coefficients cannot rescue contraction

Suppose an affine common-multiplier rail has expansion ratio R=a/b>1. For integer polynomial P with P(1)=1, formally P(E)x obeys the transported recurrence if its offset tape is still legal; the leading height difference is multiplied by P(R)−1. For the explicit interval filter P_u, P_u(R)−1=R^u(R^u−1)>0, growing rather than contracting for large u. In fact the entire construction is a rotation coding with small initial partition count, impossible as a physical near-critical rail by the [collision-time theorem](https://github.com/eliottcassidy2000/math/commit/584125e8ac0c2277228d311333aa046dec1a40d2). The following independent local obstruction is useful even at large partition counts.

Fix a finite interval coding A, irrational β and P(z)=Σ p_j z^j with integer coefficients. Include the identity phase 0 in the active phase set, even if p_0=0. If all active phases jβ mod1 (and 0) fit in one arc shorter than the minimum spacing between the cut endpoints of A, then shifted copies of distinct old boundaries never coincide, and different exponents cannot shift the same boundary to the same point since β is irrational. Thus at that point the jump in the integer output is exactly ±p_j. Binary legality on the dense orbit forces the whole output to be 0 or 1 away from all boundaries (any nonbinary interval is visited). Therefore every nonzero coefficient of P has magnitude 1.

Now choose any K with R^K≥3, and require the local arc also have length below min_(1≤k<K)||kβ||. Any two active exponents, including exponent 0, are at least K apart. For Q=P−1, nonconstant coefficients have magnitude at most 1; Q_0 has magnitude at most 2. If Q is nonzero, it has a positive degree D≥K because P(1)=1. Write D=Kl+d, 0≤d<K. The lower terms opposing its leading coefficient have sum at most (R^D−R^d)/(R^K−1)+1; the extra 1 covers the possible coefficient magnitude 2 at exponent zero. Hence
\[
|P(R)-1|=|Q(R)|\ge R^D-\frac{R^D-R^d}{R^K-1}-1\ge 1,
\]
using R^K≥3 and D≥K. If identity phase is at an extreme of the local arc, the first shifted jump also forces p_0≥0 (or the conjugate last jump), so |Q_0|≤1 and the threshold can be reduced to R^K≥2 by the same geometric argument without the extra 1.

For R=2187/2048, K=17 suffices in the general case and K=11 in the one-sided local case. For R=531441/524288 these are K=82 and K=52. Thus sufficiently tiny phase-local filters cannot give 0<|P(R)−1|<1, **even if coefficients were initially allowed to be arbitrary integers**. The key is binary legality itself bounds their jumps. This does not exclude nonlocal phase filters, where several shifted boundaries can coincide, nor arbitrary infinite libraries operating on other tapes. It resolves infinite symbolic legality and strictly separates the physical contraction gate.

### Exact dyadic replay (JavaScript)

```javascript

let K=1024n,D=1n<<K,beta=0n;for(let j=1;j<=10;j++)beta+=1n<<(K-(1n<<BigInt(j)));let A=[[0n,D/2n]],rows=[];
for(let m=2;m<=8;m++){let u=1n<<(1n<<BigInt(m)),s=(u*beta)%D,next=[];let min=D;for(let i=0;i<A.length;i++){let [l,h]=A[i],gap=(i+1<A.length?A[i+1][0]:A[0][0]+D)-h;if(h-l<min)min=h-l;if(gap<min)min=gap}if(3n*s>=min)throw Error('margin');for(let [l,h] of A)next.push([l,l+s],[l+2n*s,h],[h+s,h+2n*s]);let total=next.reduce((a,[l,h])=>a+h-l,0n);if(total!==D/2n)throw Error('measure');if(next.some(([l,h],i)=>l>=h||h>D||i>0&&l<=next[i-1][1]))throw Error('intervals');A=next;rows.push({stage:m,components:A.length,boundaryCount:2*A.length,marginBits:K.toString()-s.toString(2).length})}
console.log(rows)

```
