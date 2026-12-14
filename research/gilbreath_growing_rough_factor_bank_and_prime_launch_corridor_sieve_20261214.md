# A growing rough-factor corridor before actual next primes

The [fixed physical factor-bank obstruction](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) gives a CRT limit as X grows with the observation radius fixed. The [logarithmic CRT construction](https://github.com/eliottcassidy2000/math/blob/5c175f1b3c675a9bfb97a01867b3695f5d99bdfc/research/ramanujan_gilbreath_logarithmic_physical_factor_bank_and_prime_gap.md) forces both a logarithmic gap and logarithmic roughness on an infinite sequence. Using two sieve scales gives a **stretched-exponential physical radius**, an actual consecutive-prime gap of logarithmic size, and a count on every sufficiently large dyadic band.

Fix a nonempty finite set A of k positive half-gap addresses such that the shifts {0}∪2A are admissible, and fix 0<α<1. Put L=log X, H=exp(L^α), B≥max A an integer, and write
```
V_A(H) = ∏_(ℓ≤H) (1−ν_A(ℓ)/(ℓ−1)),
ν_A(ℓ) = #({−2a mod ℓ : a∈A} minus {0}).
```
For B=o(L), the number of prime launches P∈[X,2X] whose next prime is >P+2B and for which all P+2a, a∈A, are H-rough is
```
(1+o(1)) (Li(2X)−Li(X)) V_A(H),   and V_A(H) ∼ C_A (log H)^(−k), C_A>0.
```
If instead B=floor(c_A L) for a sufficiently small fixed positive c_A, the count is still ≫_A X/(L (log H)^k). Each named label in the count is composite and shares no factor with any distinct odd label within physical distance 2H. The result concerns **fixed named addresses**, not the nonlinear fold-selected hot addresses or the distance in prime-launch ranks.

## Lower and upper counts of rough launches

For squarefree d made of primes at most H, the forbidden residue set for a prime P has size ν_A(d)=∏_(ℓ|d)ν_A(ℓ) in the reduced classes modulo d. Its main density is g(d)=ν_A(d)/φ(d), with g(ℓ)=k/ℓ+O_A(ℓ^−2) outside finitely many collision and zero-offset primes. Hence g has sieve dimension k and its product has the asserted asymptotic by Mertens. The finitely many small factors are nonzero by admissibility.

Use the [Rosser–Iwaniec fundamental lemma](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) with level D=X^(1/4) on this sequence of actual primes. Since (log D)/(log H)→∞, the upper and lower main terms are asymptotic to the displayed product times Li(2X)−Li(X). To justify the remainder, let E(d) be the maximum absolute error for prime counts in one reduced class modulo d on the dyadic band with that logarithmic-integral main term. The total sieve remainder is bounded by Σ_(d≤D) k^ω(d) E(d). The [Bombieri–Vinogradov theorem](https://doi.org/10.1112/S0025579300005313), by partial summation, bounds Σ E(d) by X/L^N for every fixed N. Trivially E(d)≪X/φ(d); by an Euler product, Σ_(d≤D) k^(2ω(d))/φ(d)≪_k L^C for fixed C. Cauchy–Schwarz now makes the weighted remainder ≪_{k,N'} X/L^{N'} for every fixed N'. Thus the rough-launch count is asymptotic, unconditionally.

## Remove launches with a prime too early without losing the roughness savings

Fix 1≤j≤B and consider the subevent that P+2j is prime. Sieve integer starting labels to Y=X^η for a small absolute η depending on k, using the same level X^(1/4) and the upper beta-sieve. For primes ℓ≤H, exclude every residue belonging to a shift in {0,2j}∪2A; for H<ℓ≤Y, exclude only residues belonging to {0,2j}. All actual primes here exceed Y, and H eventually exceeds 2B when B≤L. The local dimensions are bounded by k+2, uniformly even when j varies, since there are at most k+2 occupied residues. If all residues are excluded at some prime the count is zero. Otherwise the upper sieve gives at most a constant times X times this mixed product, with error ≪_k X^(1/4)L^{O_k(1)}: the integer count error per CRT residue is bounded and the sum of (k+2)^ω(d) satisfies this bound. Take η small enough that the upper-sieve factor at this fixed level ratio is bounded in terms of k.

For j∈A the product is ≪_A L^(-2)(log H)^(-(k−1)). For j∉A there are k+2 truly distinct shifts, and the corresponding product is
```
≪_A L^(-2)(log H)^(-k) · F(j) ∏_(a∈A) F(|j−a|),
F(n)=∏_(ℓ|n)(1+C_k/ℓ).
```
Indeed the only exceptional larger primes below H divide a fixed nonzero difference from the old shifts, or one of j,j−a. The ratio to the full-occupancy factor at those exceptional larger primes is at most 1+C_k/ℓ. Factors at the finitely many small primes are absorbed. Between H and Y exactly two classes are occupied, and Mertens converts that second factor to order (log H/log Y)^2. Every fixed moment of F has a bounded mean on initial intervals by expanding its multiplicative divisor sum with local increment O(1/ℓ), since the weighted Euler product with an additional factor 1/ℓ converges. Hölder, also on the translated arguments |j−a|, therefore bounds the sum of the displayed weights over j∉A, j≤B, by O_A(B). This avoids a spurious log factor from maximizing the singular series separately over all j.

Summing both subevents, then dividing by the rough-launch asymptotic, prices all early primes by
```
O_A((log H + B)/L) + o(1).
```
For B=o(L) this is o(1); for B=c_A L the same expression is eventually less than 1/2 when c_A is sufficiently small. The gcd claim follows because any common odd prime divisor divides the half-difference, at most H. All auxiliary fixed cache primes are absorbed once H exceeds them. This proof does not require prime tuple asymptotics or a large-gap upper bound.

## Combining a power-size lookback with a two-sided logarithmic corridor

[The power-radius result](https://github.com/eliottcassidy2000/math/blob/20d8e6192fe7b01e88a93d84f3bfcdeda168280d/research/gilbreath_power_radius_factor_bank_sieve_obstruction_20261214.md) removes potential primes up to a square-root-logarithmic distance (and a little further); the [phase-adaptive subpower result](https://github.com/eliottcassidy2000/math/blob/884765c93a3130c971ad53dca2318c2e494244b7/research/gilbreath_adaptive_fixed_wheel_factor_bank_subpower_radius_20261214.md) gives an asymptotic in a two-sided little-o-logarithmic window. Keeping the **same mixed-scale sieve** for every unnamed shift, then averaging its collision factors, combines the strong endpoints: there are constants δ,c>0 depending on A such that **every sufficiently large dyadic band has ≫_A X/L^(k+1) prime launches with no other prime at distance ≤2 floor(c L) on either side, and all the named odd labels have least prime factor >X^δ.**

Indeed take H=X^δ with δ sufficiently small in terms of A and smaller than η. The lower fundamental lemma supplies at least (1/2)(Li(2X)−Li(X))V_A(H), because the fixed level ratio 1/(4δ) can be made as large as needed; a relative asymptotic is not asserted at a fixed δ. The remainder estimate is unchanged. The mixed upper sieve and averaged products above depend on no positive lower bound on δ. They work for negative shifts too, replacing j and j−a by their absolute values in F and noting that all P+2j under consideration remain >Y. The ratio of the total two-sided contamination to the lower rough count is therefore at most C_A(δ+c)+o(1). First choose δ small, then c small, to make this less than 1/2. The lower count has order X/L^(k+1) because both δ and c are now fixed. This improves the corridor width at a power-size factor radius without conditioning on a long fold or assuming independence of prime signs.

## Uniform over moving addresses in the logarithmic window

The powers and constants can be chosen from **cardinality alone**, even when nailing down a different mask in each dyadic band. Fix k. There are δ_k,c_k,b_k>0 such that the two-sided power-radius count is at least b_k X/L^(k+1), uniformly over every admissible **k-element A=A_X⊂[1,floor(c_k L)]**. The growing subpower asymptotic is likewise uniform in the location of the k addresses when max A≤B=o(L). This does not say that a mask chosen separately at each individual prime has the same distribution.

To see uniformity, do not replace V_A(H) by a fixed-A singular-series constant. For ℓ≤H, the base integer product (sifting P and all named offsets) has the exact identity
```
∏_(ℓ≤H) (1−#({0}∪2A mod ℓ)/ℓ) = V_A(H) ∏_(ℓ≤H) (1−1/ℓ).
```
All lower-sieve dimension bounds are uniform: g(ℓ)≤k/(ℓ−1) for large ℓ, and by admissibility any finitely many small factors are uniformly separated from zero for fixed k. In particular V_A(H)≫_k(log H)^(−k); the weighted progression remainder is unchanged. The beta-sieve product condition used for the upper estimates is equally uniform from g(ℓ)≤(k+2)/ℓ and bounded small-prime factors, omitting an impossible residue case.

For j∈A the mixed upper product is exactly the base product times the ordinary two-prime product above H, which is O(V_A(H) log H/L²). For j∉A, write ρ(ℓ)=#({0}∪2A mod ℓ). If 2j is a new class at ℓ≤H, the quotient of the enlarged product's factor by the base factor is (ℓ−ρ−1)/(ℓ−ρ)≤1−1/ℓ. If 2j collides (or at 2), no new factor is removed; relative to 1−1/ℓ the penalty is ≤(1−1/ℓ)^(-1). Outside 2, collisions occur only at prime factors of j or some j−a. Thus the off-menu bound is O_k(V_A(H) L^(−2) F(|j|)∏ F(|j−a|)), without a singular factor depending on the locations of the old offsets. The Hölder average remains uniformly O_k(B) since |j−a|≤2B, all j−a in that sum are nonzero, and each translated argument has bounded multiplicity. Cancel V_A(H) against the lower bound before selecting δ_k and c_k. This strengthens the fixed-menu power-radius theorem to a varying-menu bound, not the unresolved conditioning on an actual hot mark.

## Growing-wheel selectors: condition on a polylogarithmic modulus

Fix k and C>0. The same conclusion survives a wheel selector whose modulus Q=Q_X may grow with X and satisfy Q≤L^C. Fix any reduced phase b modulo Q and any admissible k-menu A=A_(X,b) on that phase's **blank local prime tape**, with gcd(b+2a,Q)=1 for each named a. Define
```
V_(A,Q)(H)=∏_(ℓ≤H,ℓ∤Q) (1−ν_A(ℓ)/(ℓ−1)),
B_Q=floor(c_k L φ(Q)/Q).
```
Assume the named addresses are in [1,B_Q]. For some δ_k,c_k>0, with H=X^δ_k, there are
```
≫_k X V_(A,Q)(H)/(φ(Q)L)  ≫_k X/(φ(Q)L^(k+1))
```
launches P in the specified phase with no other prime within distance 2B_Q on either side, and all named labels H-rough. The onset of the bound may depend on C. In particular B_Q≫_k L/log log(3Q) by the standard totient bound. An adaptive decision using the growing wheel and all prime-indicator bits in this blank window therefore still faces a counterexample in *each* phase where it issues a compatible, admissible menu of this size. No such result is claimed for a long-fold selector.

**Proof.** In the lower sieve restrict primes to b mod Q, then use only sieve primes not dividing Q. The d-th CRT classes are modulo Qd with (d,Q)=1, multiplying the progression main term by g(d)/φ(Q). At level D=X^(1/4) the moduli Qd are eventually ≤X^(1/3), so unweighted Bombieri–Vinogradov and the same Cauchy–Schwarz argument make the error X/L^N for every N. This is negligible relative to the lower bound even after division by φ(Q)≤L^C. The dimension condition and lower product stay uniform. In the upper sieve on integers in phase b, the main length is X/Q and the local factors omit primes dividing Q; its per-class error is still O(1). A proposed prime P+2j incompatible with b mod Q is impossible, since the proposed label is larger than every prime dividing Q. Otherwise use exactly the same root counts on primes outside Q. Since H>Q for large X, all prime factors of Q lie below H. The base factor ∏_(ℓ≤H,ℓ∤Q)(1−1/ℓ) has size O((Q/φ(Q))/log H), so the first Q/φ(Q) restores the correct prime-scale normalization X/φ(Q). A named candidate j∈A then contributes relative O_k(log H/L), just as before. For a distinct proposed neighbor there is one additional product over primes outside Q, costing an additional factor Q/φ(Q) in the upper bound. The shifted collision weights still average O_k(B_Q), so their total relative cost is O_k(B_Q·Q/(Lφ(Q))). This is absorbed by c_k. Take δ_k and c_k small in that order. All integer-sieve errors, including summing over the O(L) neighbor sites, remain negligible compared to the lower bound uniformly in Q.

## Removing the totient loss by also sifting the candidate offsets

The preceding B_Q restriction is not necessary for polylogarithmic wheels. For fixed k,C, take B=floor(c_k log X) even when Q≤(log X)^C; retain the same hypotheses max A≤B and gcd(b+2a,Q)=1. The obstruction and its count in each phase still hold. The extra factor Q/φ(Q) in the upper neighboring-prime estimate is canceled by averaging the collision weights only over possible offsets j, which must satisfy gcd(b+2j,Q)=1.

Here is the needed uniform estimate. For each fixed u≥1 and fixed C, with B comparable to log X, for any |t|≤B,
```
Σ_(0<|j|≤B, j≠t, gcd(b+2j,Q)=1) F(|j−t|)^u  ≪_(k,u) B φ(Q)/Q
```
for all sufficiently large X depending on C. The progression b is reduced, so the prime 2 costs only a factor at most 2. Write F(n)^u=Σ_(d|n) g_u(d) with nonnegative squarefree multiplicative weights g_u(ℓ)=O_(k,u)(1/ℓ). For d>B^(1/3), ignore the wheel and count at most O(B/d+1) values in its class; these terms cost O(B^(5/6)+(log B)^O(1)) using the convergent Euler product for Σ g_u(d)/√d and the bound Σ_(d≤2B) g_u(d)≪(log B)^O(1).

For d≤B^(1/3), inspect the progression j≡t mod d. At primes ℓ dividing both d and Q the condition is fixed; ignore it for an upper bound whenever compatible (if incompatible the count is zero). At each odd ℓ dividing Q but not d, one residue of the progression parameter is forbidden. Use the upper fundamental lemma with level B^(1/8) and sifting range B^ε for a sufficiently small absolute ε. This bounds the count by
```
O((B/d) (φ(Q)/Q) · ∏_(ℓ|gcd(d,Q))(1−1/ℓ)^(-1) + B^(1/8)).
```
Indeed prime factors of Q above B^ε have a product of omitted local corrections 1+o(1): their number is at most log Q/(ε log B)=O_C(1). The integer remainder at each squarefree sieve modulus is O(1), since there is one CRT residue of the progression parameter. Summing the main terms over d with g_u(d)/d gives a bounded Euler product even with the local gcd correction, and summing the errors costs only B^(1/8)(log B)^O(1). These errors are o(Bφ(Q)/Q) by the standard totient bound. This proves the estimate with constants uniform in the phase and address translations; C affects when the bound starts, not the leading bound once the omitted-prime product is ≤2.

Use Hölder with u=k+1 on the k+1 collision factors F(|j|), F(|j−a|), j∉A. The weighted offset sum is now O_k(Bφ(Q)/Q), exactly canceling Q/φ(Q) in the progression-normalized upper sieve. The named offsets still cost O_k(δ) relative to the rough population. Selecting δ and then c_k small proves the strengthened logarithmic window. This is a property of wheel-admissible offsets; it does not turn a bounded local selector into a model of the actual chamber of the entire Gilbreath fold.

## Bounded audit, not a numerical prediction of the asymptotic

Among 70,435 launches between one and two million, for A={1,3}, H=127, there are 2,629 rough launches and 130 have a next-prime gap >24. At H=997 only one satisfies that gap test in the band: 1,822,277→1,822,307, with least prime factors 1,277 and 1,181 at the two named sites. The high-H count at this scale excludes many prime labels and should not be read as a test of an asymptotic error rate. The archival [rough odd-interval obstruction](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3426-rough-composite-odd-interval-collision-and-dyadic-clique-law.md) motivates separating local gcd geometry from prime occurrence, while the [adaptive rank sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/9da18249849aa4c85902e569a3d44badce37897c/abstract-concepts/adaptive-prime-rank-one-sieve-box.md) supplies the use of averaged, not worst-case, singular weights.

```js

function sieve(N){const l=new Uint32Array(N+1),p=[];for(let i=2;i<=N;i++)if(!l[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)if(!l[j])l[j]=i;}return {l,p};}
const X=1000000,{l,p}=sieve(2*X+10000),A=[1,3],out=[];
for(const z of [13,31,127,509,997]){
 let V=1;for(const q of p){if(q>z)break;const E=new Set(A.map(a=>((-2*a)%q+q)%q).filter(s=>s!==0));V*=1-E.size/(q-1);}
 for(const B of [3,7,12]){
  let rough=0,protectedCount=0,tot=0,fixture=null;
  for(let i=0;i<p.length-1;i++){
   const P=p[i];if(P<X||P>2*X)continue;tot++;
   if(A.some(a=>l[P+2*a]>0&&l[P+2*a]<=z))continue;
   rough++;
   if(p[i+1]<=P+2*B)continue;
   protectedCount++;
   if(!fixture)fixture=[P,p[i+1],...A.map(a=>l[P+2*a])];
  }
  out.push({z,B,tot,rough,protectedCount,expected:Math.round(tot*V),fixture});
 }
}
const at=out.find(e=>e.z===997&&e.B===12);if(at.protectedCount!==1||at.fixture.join()!=='1822277,1822307,1277,1181')throw Error('fixture');
console.log(out);

```
