# Profinite staircase moment sets: exact positive-Haar criterion and a fat nowhere-dense carrier

This concerns the **ordinary standard Young tableaux of staircase shape**, not a claim that their major-index distribution identifies a tournament tiling. It extends the [dyadic moment frontier](https://github.com/eliottcassidy2000/each-problem/commit/4756aa324c1c8908ce47a23da5f1f3a601719381) and the [finite odd-modulus optimum](https://github.com/eliottcassidy2000/each-problem/commit/de8cd37822ac5e395348cbcf5df061add8af5745) to a simultaneous all-divisor problem in a profinite row-coordinate. The novel part is the exact Haar measure criterion for arbitrary prime sets, not another fixed-modulus formula.

## 1. Finite hook test and compatible center

For staircase δ_r=(r,r−1,...,1), N=r(r+1)/2, let F_r(z)=Σ_T z^maj(T). The ordinary Stanley q-hook formula (Enumerative Combinatorics vol. 2, Corollary 7.21.5) is z^b [N]_z! / ∏_cells [h]_z. Every hook is odd; hook 2u+1 occurs r−u times, 0≤u<r. At a primitive d-th root, exact vanishing order is floor(N/d) minus the total multiplicity of hooks divisible by d. For even d this is floor(N/d). For odd d=2t+1, write r=ad+b, 0≤b<d. The full d-row blocks of the hook multiplicity cancel the corresponding full contribution to floor(N/d) because

    Σ_(j=0)^(a−1) (r−t−jd) = (a²d+a(2b+1))/2.

An extra last block contributes max(b−t,0). Thus the order is floor(b(b+1)/(2d))−max(b−t,0) = floor(c(c+1)/(2d)), c=min(b,d−1−b). The reflection identity follows from b+c=d−1. Exact Fourier inversion of the marked residue moment sums shows that the number of equal moment layers modulo q is the minimum of these orders over divisors d>1 of q: applying (z d/dz)^j first gives a nonzero value when j reaches this minimum. This extends the finite hook count without an assumption of independent roots of unity.

Fix target s≥1 meaning equal raw moments of degrees 0,...,s−1. Define

    m_d=min{m≥0 : m(m+1)≥2ds}.

For each odd divisor d>1 the allowed row residues are exactly the central interval

    m_d ≤ r mod d ≤ d−1−m_d.                                (1)

The center (d−1)/2 works iff floor((d²−1)/(8d))≥s; the maximum is monotone in odd d, hence a prime p supports s layers iff floor(p/8)≥s. For q with smallest odd prime p, choose r≡(q_odd−1)/2 mod q_odd, which centers every odd divisor. Taking r sufficiently large handles the even divisors. Thus the maximum over r for any q with odd part>1 is floor(p/8), as in the separate finite theorem. Pure powers of two have no such finite global ceiling. We now ask for (1) simultaneously at **all finite moduli supported by a set of odd primes**.

## 2. Theorem: exact Haar criterion in the profinite row coordinate

Let P be a nonempty set (finite or infinite) of odd primes, and let G_P=∏_(p∈P) Z_p with normalized product Haar measure. Every odd integer d>1 whose prime factors belong to P defines an exact residue r mod d on this product. Write A_s(P) for the set of profinite rows satisfying (1) for **every** such d.

**Theorem.**
1. A_s(P) is nonempty iff floor(p/8)≥s for every p∈P.
2. In the nonempty case,
   
       Haar(A_s(P))>0  iff  Σ_(p∈P) p^(−1/2)<∞.              (2)

   In particular every nonempty finite-prime carrier is a positive-measure nowhere-dense closed set with no isolated finite residue restriction making all later constraints automatic.
3. No ordinary integer row parameter lies in A_s(P); the set is nowhere dense even in the positive-measure case.

This is a profinite limiting compatibility of finite hook-polynomial constraints. There is no actual infinite staircase tableau being counted, and no ordinary integer row count can satisfy all moduli.

**Proof of nonemptiness.** Necessity follows already from the prime conditions. Conversely the profinite row r=−1/2 lies at (d−1)/2 modulo every odd d. The prime condition ensures that all odd d supported on P have maximal order at least s by monotonicity of the central maximum. Hence this single compatible point satisfies every divisor condition even though the ordinary finite staircase cannot.

**Measure zero when the series diverges.** The exclusions at distinct prime moduli are independent under the product Haar law. Their exact probabilities are 2m_p/p. Since m_p≥sqrt(2sp)−1, they are bounded below by a positive constant (depending on s) times p^(−1/2) once p is large. Thus if the series diverges the product of the probabilities of surviving the independent prime conditions is zero. The full all-divisor set is contained in this prime-only set, hence also has measure zero. This argument does not need any independence for composite divisors.

**Positive measure when the series converges.** The sum of d^(−1/2) over all P-smooth positive d is finite:

    Σ_(d supported on P) d^(−1/2) = ∏_(p∈P) (1−p^(−1/2))^(−1) <∞.

Choose a large finite P-smooth modulus M divisible by every P-smooth d≤L, and condition on the central residue r≡(M−1)/2 mod M. The cylinder has Haar mass 1/M. All conditions for d|M are now automatic. For d not dividing M, put g=gcd(d,M). Conditional on the chosen cylinder the d-residue is uniform over the class r≡(g−1)/2 mod g; this is exactly the shared CRT ledger. If g≥2m_d+1, its minimum and maximum representatives already lie inside the allowed interval and the conditional exclusion is empty. Otherwise the two end intervals of length m_d contain at most 2(m_d/g+1) representatives of this residue modulo g. Multiplying by g/d gives conditional probability of failure at most

    2(m_d+g)/d ≤ 6m_d/d ≪_s d^(−1/2).

This estimate is uniform in M, including its common factors with d. The union bound over all d not dividing M is at most C_s Σ_(d>L, P-smooth) d^(−1/2), tending to zero. Taking L large, the conditional chance of surviving all omitted constraints is positive (in fact arbitrarily close to one), and multiplying by 1/M proves positive Haar mass. This proof specifically retains the common gcd; multiplying independent composite probabilities would not be valid.

**Closed nowhere-dense set with no ordinary rows.** Each condition is a clopen cylinder, so their intersection is closed. Fix any basic open cylinder and any one p∈P. Extend its finitely specified p-adic digits by zeros, giving an ordinary nonnegative integer a in that coordinate. For sufficiently large j, a<m_(p^j) since m_(p^j)→∞. The resulting point fails (1), in a clopen subcylinder. Hence no open cylinder is contained in A_s(P). Similarly a fixed integer row r≥0 eventually lies below m_(p^j); a negative integer row has residue p^j+r near the opposite endpoint and fails as well. ∎

For finite nonempty P satisfying the prime condition this produces a literal compact positive-measure nowhere-dense subset of a finite product of p-adic integers, of full ambient Haar dimension. It is a fat arithmetic set in the profinite parameter, not a source of infinitely many ordinary integer rows meeting all moduli simultaneously.

## 3. Exact finite prime-power density computation

For P={p}, a fixed s, put d_j=p^j, m_j=m_(d_j), and let A_j count residues satisfying all conditions through level j. Define F_j(x) to count these residues in [0,x) for 0≤x≤d_j, with F₀(x)=x for 0≤x≤1, A₀=1. Periodically extend via

    G_j(x)=floor(x/d_j) A_j + F_j(x mod d_j).

Then the central interval at the new digit gives

    F_j(x)=G_(j−1)(clamp(x,m_j,d_j−m_j)) − G_(j−1)(m_j),
    A_j=F_j(d_j).

If the allowed interval is empty, set F_j=0. This is exact integer recursion, not enumeration of p^j integers. Density decreases to Haar(A_s({p})), and its error after level j is at most Σ_(l>j) 2m_l/p^l by the union bound.

At the first viable odd prime p=11 and s=1, exact successive counts A₁,...,A₁₂ are

    1,9,91,983,10753,118105,1298553,14282147,
    157097163,1728047563,19008452693,209092746333.

The last ratio is 209092746333/11^12≈0.06662339274. For l=13+2k, m_l≤ceil(sqrt(2·11^l))≤5·11^(6+k)+1; for l=14+2k use sqrt2<3/2. The tail is bounded by 13/(10·11^6)+2/(10·11^12). Consequently
    
    0.0666226 < Haar(A_1({11})) < 0.0666234.

Both inequalities can be checked using integers; the lower bound is a certified union-bound bracket, not the exact closed-form value. A replay:

```js
const p=11n,s=1n,n=[1n],m=[0n],A=[1n];
function minThreshold(d,s){let l=0n,h=1n;while(h*(h+1n)<2n*d*s)h*=2n;while(h-l>1n){let c=(h+l)>>1n;if(c*(c+1n)>=2n*d*s)h=c;else l=c}return h}
function pref(j,x){if(!j)return x;let y=x<m[j]?m[j]:x>n[j]-m[j]?n[j]-m[j]:x;if(n[j]-m[j]<m[j])return 0n;return periodic(j-1,y)-periodic(j-1,m[j])}
function periodic(j,x){return (x/n[j])*A[j]+pref(j,x%n[j])}
for(let j=1;j<=12;j++){n[j]=p*n[j-1];m[j]=minThreshold(n[j],s);A[j]=pref(j,n[j]);}
if(A[12]!==209092746333n)throw Error("density replay");
const D=n[12],L=10n*A[12]-13n*11n**6n-2n;
if(L*10000000n<=666226n*10n*D||A[12]*10000000n>=666234n*D)throw Error("density bracket");
```

## Typed connections

The [March staircase/evacuation source](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd) and [dyadic wall](https://github.com/eliottcassidy2000/each-problem/commit/4756aa324c1c8908ce47a23da5f1f3a601719381) give the cyclotomic observable. The [finite odd threshold](https://github.com/eliottcassidy2000/each-problem/commit/de8cd37822ac5e395348cbcf5df061add8af5745) supplies the center and the counterexample to prime-only tests. [Coupled denominator rays](https://github.com/eliottcassidy2000/math/commit/6a6c0a279eb4fb4de5f9745cde4c4a675d0836e3) motivate retaining the gcd in the conditional estimate. Finally the [Collatz finite digit pressure gap](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad) is a related but distinct example of how full finite-level compatibility and Haar measure differ from a literal integer orbit. No transfer to tournament H, Gilbreath primes, or the ordinary Collatz conjecture is asserted.
