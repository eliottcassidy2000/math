# Fixed half-gap masks can escape polynomially many prime-launch ranks

**Unconditional, fixed masks.** The [fixed physical-radius theorem](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) explicitly leaves prime ranks open. Here a bounded rank bank, or even a sufficiently small polynomial rank bank, fails for predetermined admissible addresses. The result still does **not** say that an actual Gilbreath fold ever selects such a mask.

## Theorem

Let A be a fixed nonempty finite set of positive integers, k=|A|, such that {0} union 2A misses at least one class modulo every prime. There is a constant ε>0 depending only on k. Write z=X^ε, K=floor(z/(log X)^(k+2)), and B=floor(sqrt(log X)). For all sufficiently large X there are ≫_A X/(log X)^(k+1) primes P=p_i in (X,2X] such that:

1. The immediate next prime exceeds P+2B.
2. Each n_a=P+2a, a∈A, is composite and has no prime factor ≤z.
3. Every odd integer distinct from n_a in the interval [p_(i−K),p_(i+K)+2B] is coprime to n_a.

In particular, even the bank containing **every** trial odd label at half-gap 0,…,B at each of the previous K prime launches supplies no nontrivial sharing witness. The result also holds for the symmetric bank of K launches on each side. A fixed finite extra cache of integer labels cannot help once z exceeds its prime factors. The claim does not cover arbitrary offsets attached to earlier launches or direct factoring.

## Proof

### 1. Force composites while sifting up to a power of X

For each a choose a distinct prime q_a∈(z,z²] and impose P≡−2a (mod q_a). These choices give one reduced class modulo Q=∏q_a: for large X all q_a exceed 2 max A. Each chosen q_a is smaller than X when 2ε<1, so this condition certifies a proper factor, not just roughness.

For a sifting prime ℓ≤z let ν_A(ℓ) count the distinct nonzero classes −2a modulo ℓ, and let g(ℓ)=ν_A(ℓ)/(ℓ−1). The multiplicative density for squarefree d with factors ≤z is g(d), by CRT on reduced classes. Put M=li(2X)−li(X), V_A(z)=∏_(ℓ≤z)(1−g(ℓ)). For each assigned tuple the sequence of primes in its reduced class modulo Q has expected unsifted mass M/φ(Q); its remainder at d is bounded by k^ω(d) E(dQ), where E(m) is the largest absolute prime-counting error in a reduced class mod m on (X,2X]. The sieve dimension bound is uniform in Q: use ν_A≤k and Mertens' product, with the finitely many small primes bounded separately. Admissibility gives g(ℓ)<1.

Take sieve level D=X^(1/4), and choose ε small so D Q≤X^(1/3) and log D/log z=1/(4ε) is sufficiently large for the fixed-dimension [fundamental lemma, Lemma 2.5](https://doi.org/10.1112/S0010437X24007632). Then the lower estimate for the sifted count is at least half its expected mass (M/φ(Q)) V_A(z), minus the absolute remainder sum. This uses the usual upper and lower weights with absolute value at most one. In the sum over assignments, the prime separation d supported on primes ≤z and Q supported on primes >z makes the decomposition m=dQ unique. For each Q there are at most k! assignments. Thus the aggregate error is bounded by k!∑_(m≤X^(1/3)) k^ω(m) E(m).

For clarity, that weighted error is O_(k,T)(X/(log X)^T) for every fixed T. [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313) gives unweighted sums of E(m) with arbitrary logarithmic saving at this level. Cauchy–Schwarz with weights E(m), the crude E(m)≪ X log X/m for m≤X^(1/3), and ∑_(m≤X^(1/3)) k^(2ω(m))/m ≪_k (log X)^(k²) give the assertion. The last bound follows by expanding the Euler product. This also works for the one extra endpoint shift below with k+1 in place of k.

Now V_A(z)≍_A (log z)^(-k), since outside the finitely many primes dividing offsets or offset differences, g(ℓ)=k/(ℓ−1). The sum of 1/φ(Q) over assigned tuples tends to (log 2)^k: Mertens gives ∑_(z<q≤z²)1/(q−1)→log 2 and collisions of chosen primes cost o(1). Each P is counted at most O_(k,ε)(1) times, since each positive label ≤3X has at most log(3X)/log z prime factors greater than z. This gives ≫_A X/(log X)^(k+1) different launches where every named label is rough and composite.

### 2. Require the genuine next prime to be beyond the trial region

A prime P+2j at an address j∈A is already impossible. For j≤B with j∉A, a launch spoiling the long-gap condition belongs to the upper sieve on the prime base with translated rough mask A∪{j}; a prime P+2j>X automatically passes roughness. If the enlarged set is inadmissible its offending prime is at most k+2, and there are no such rough launches for large X. Otherwise compare products. At every prime not dividing

    2j ∏_(a∈A) (j−a),

the extra class is new and nonzero, so the ratio of local factors is at most 1−1/ℓ. At collision primes the ratio is at most one. The product of the collision corrections (1−1/ℓ)^(-1) is O_A(log log X): for ℓ≤log X use Mertens, and the number of larger collision primes is bounded in terms of k, since that nonzero integer has size (log X)^O_A(1). Consequently

    V_(A∪{j})(z) ≪_A V_A(z) (log log X)/(log z)

uniformly in this range. The upper fundamental lemma at D=X^(1/4), with the same uniform dimension bound and weighted remainder control, bounds the total over j≤B by O_A(X B log log X/(log X)^(k+2)), plus an arbitrarily small logarithmic error. This is o(X/(log X)^(k+1)). The proof in fact allows any B≥max A that is o(log X/log log X).

### 3. Convert physical clearance to rank clearance without conditioning on individual gaps

For P=p_i in (X,2X], sum p_(i+K)−p_(i−K) over the launches. Each elementary prime gap contributes at most 2K times and all endpoints lie in [2,3X] for large X, by the prime number theorem and K=o(X/log X). The sum is O(K X). Thus only O(K X/z)=O(X/(log X)^(k+2)) launches have span greater than z, negligible against Step 1 even after all sift conditions. On the remaining launches every tested odd label lies within distance z+2B<2z of each n_a. A shared odd prime factor would divide half their nonzero difference and hence be less than z. That contradicts roughness.

## Finite control and scope

At P=88301, with A={1,3}, B=6 and z=200, the next prime is 88321. The two named composites are 88303=227·389 and 88307=233·379. The tenth preceding and following primes are 88129 and 88463, so every odd label in [88129,88475] distinct from either target is coprime to that target. Independent replay by elementary division:

~~~js
function prime(n) {
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const p=88301,z=200,B=6,K=10;
const P=Array.from({length:800},(_,i)=>p-400+i).filter(prime),i=P.indexOf(p);
if(P[i-K]!==88129||P[i+1]!==88321||P[i+K]!==88463||P[i+1]<=p+2*B)throw Error('rank fixture');
for(const [n,u,v] of [[88303,227,389],[88307,233,379]]) {
 if(u*v!==n||!prime(u)||!prime(v)||Math.min(u,v)<=z)throw Error('factor fixture');
 for(let x=P[i-K];x<=P[i+K]+2*B;x+=2)if(x!==n&&gcd(n,x)>1)throw Error('shared factor');
}
~~~

The old [August rough-composite odd-interval law](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3426-rough-composite-odd-interval-collision-and-dyadic-clique-law.md) turns short relations modulo a rough composite into exact relations. Here the short relation is the difference of two actual labels. The new conversion preserves the rank mark via a first moment over real prime gaps; it does not replace actual ranks by a fixed arithmetic lattice.

The remaining proof question is correlation: does a genuinely fold-selected hot mask hit these rough-launch sets, or can the fold force its hot labels into different residue patterns? A fixed-window factor-sharing guarantee cannot follow from admissibility of the named positions alone. This is not a failure of Gilbreath, of the computed replay, or of using a factor source outside the specified bank.
