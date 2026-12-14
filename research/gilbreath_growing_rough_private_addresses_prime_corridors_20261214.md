# Rough private addresses in growing genuine prime corridors

This extends the [fixed physical factor-bank density](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md), not the [chronological anchor-bank bound](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) in prime-launch ranks.

Fix k. Allow a set A=A(X)⊂[1,B] of k distinct named half-gaps, chosen independently of the individual launch P in (X,2X]. Assume {0}∪2A is admissible. Let H→∞ with log H=o(log X), and B=o(log X). Write

    ν_p(A) = #({−2a mod p : a ∈ A} minus {0}),
    V_A(H) = product_(p≤H) (1−ν_p(A)/(p−1)).

Then uniformly over these masks, the number of launch primes P in (X,2X] for which **the immediate next prime is above P+2B and every P+2a is coprime to all primes ≤H** is

    (1+o(1)) [π(2X)−π(X)] V_A(H).

More precisely, conditional on meeting the roughness restrictions, the fraction with a prime among the next B odd positions is O_k((B+log(2H))/log X). The named addresses are therefore composite but physically unshareable out to half-distance H, as in the fixed-mask theorem. A fixed cache is eventually absorbed in H. Neither H nor B is required to be constant. This does not select the actual hot addresses of the fold; in particular the proof does not permit the mask to depend on the launch residue.

## Sieve input on the prime-launch sequence

Use [Vaughan's Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf) and the [fixed-dimension fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/#:~:text=Lemma%2017%20(Fundamental%20lemma). Work at divisor level L=X^(1/3). Forbidden classes are reduced classes, so their multiplicative density is ν_p/(p−1). The error at a squarefree modulus d is bounded by k^ω(d)E_d, where E_d is the maximum prime-counting progression error on (X,2X]. Weighted Bombieri–Vinogradov here follows by Cauchy–Schwarz: Σ k^ω(d)E_d≤(ΣE_d)^(1/2)(Σk^(2ω(d))E_d)^(1/2). The second factor squared is X times a fixed power of log X, by E_d≪ X log²X/d and the Euler product for Σ k^(2ω(d))/d. Thus the weighted error is O_k,J(X/log^J X) for any fixed J. The same argument holds with k+1 forbidden classes. All constants are uniform in the offsets.

The admissibility assumption prevents saturated local obstructions and gives V_A(H)≫_k(log(2H))^(−k): away from the finitely many primes ≤2k+2, use the bound ν_p≤k and compare with the kth Mertens product. Sieve dimension at most k is uniform in the mask by the same comparison. Because log L/log H tends to infinity, the fundamental lemma counts the rough launches with relative error o(1).

## Price the arrival of a next prime inside the corridor

For a given j≤B, additionally forbid P≡−2j mod p for all p≤Z=X^(1/30), excluding the zero residue. This is necessary for a prime at P+2j. For large X, H≤Z. Apply the upper-bound fundamental lemma (level L and now fixed logarithmic ratio) to the combined sieve on prime launches. Its local product V_j divided by V_A(H) is a one-new-residue product. If a local factor is zero the event is empty, since the prime labels exceed Z.

For j∉A the new class is distinct and nonzero except at primes dividing j or some j−a. At a nonexceptional p≤H the local ratio is 1−1/(p−1−ν_p(A)), at most 1−1/p; the analogous p>H factor is 1−1/(p−1), also at most 1−1/p. Ignoring exceptional primes gives

    V_j/V_A(H) ≪ [g(j) product_(a∈A) g(|j−a|)]/log X,
    g(t)=t/φ(t) for positive t.

The product averages O_k(1) over j≤B, j∉A. Indeed every fixed power of g has bounded mean: expand g(t)^s into a sum over squarefree divisors with prime coefficients (1−1/p)^(−s)−1=O_s(1/p); the sum of those coefficients divided by the divisor converges. Hölder handles the k+1 shifted factors, whose nonzero arguments have absolute value at most B with multiplicity at most two. For j∈A, the extra condition at primes ≤H is already present. Its remaining product is bounded by O(g(j)log(2H)/log X). To make the stated error uniform even for varying masks, use only exceptional primes dividing j **above H**: their product is uniformly bounded when H is at least log(2B), and otherwise the general bound g(j)≪log log(3B) is available. The stronger bound actually needed follows by charging these exceptional factors to the corridor length: if any j∈A has a prime divisor above H, then B≥j>H and g(j) on primes above H is ≤O(g(j))≤O(j/H); hence log(2H) times that product is O(B+log(2H)). If none does, the factor is one. There are only k such j. Summing all arrivals therefore costs at most the fraction claimed above, with a negligible weighted-BV error.

The exact CRT limit is preserved even when both scales grow. Unlike a fixed-modulus estimate, the argument reaches arbitrary subpower H. It still supplies no independence between an actual fold-selected mask and the launch.

The following finite count of A={1,3} simply distinguishes rough launches from the smaller count with no early prime. It is not evidence about the asymptotic error constant.

```js
const N=6_000_100, C=new Uint8Array(N), P=[];
for(let r=2;r<N;r++)if(!C[r]){P.push(r);if(r*r<N)for(let u=r*r;u<N;u+=r)C[u]=1;}
for(const [X,H,B] of [[100000,13,3],[500000,31,4],[2500000,61,5]]){
 const S=P.filter(p=>p<=H),V=S.reduce((v,p)=>{const q=new Set([1,3].map(a=>(-2*a%p+p)%p));q.delete(0);return v*(1-q.size/(p-1));},1);
 let total=0,rough=0,corridor=0;
 for(let i=0;i<P.length&&P[i]<=2*X;i++){
  const x=P[i];if(x<=X)continue;total++;
  if(S.some(p=>(x+2)%p===0||(x+6)%p===0))continue;rough++;
  if(P[i+1]>x+2*B)corridor++;
 }
 console.log({X,H,B,V,total,rough,corridor});
}
```


## Power reach and a logarithmic corridor in both directions

The same proof improves the [power-radius construction with a square-root-log corridor](https://github.com/eliottcassidy2000/math/blob/20d8e6192fe7b01e88a93d84f3bfcdeda168280d/research/gilbreath_power_radius_factor_bank_sieve_obstruction_20261214.md). There exist constants δ=δ(k)>0 and τ=τ(k)>0 such that, for every large X and **every** admissible deterministic k-mask A⊂[1,τ log X], there are ≫_k X/(log X)^(k+1) launch primes P∈(X,2X] with no other prime in [P−2τ log X,P+2τ log X] and all named labels coprime to the primes ≤X^δ.

Choose H=X^δ with δ<1/30 small enough that the lower fundamental lemma gives at least half the prime mass times V_A(H). Use exactly the same upper sieve for −τ log X≤j≤τ log X, j≠0. The products in the j∉A bound average O_k(1) over the signed window too, by using absolute distances and the interval [1,2τ log X]. For j∈A, j is now smaller than H, so there are **no** exceptional primes above H. Consequently the sum of all the unwanted near-prime events is at most O_k(τ+δ) times the prime mass times V_A(H), plus a negligible uniform remainder. The constants for the upper sieve depend on the fixed choice Z=X^(1/30) and k, not on δ or τ. Choose δ and τ so this sum is less than a quarter of the prime mass times V_A(H). The retained count follows from the uniform lower bound on V_A(H). Unlike the subpower statement, this is only a lower bound, not a full asymptotic when δ is fixed.

This forces a polynomial physical lookback barrier and two logarithmic prime gaps at the same center. It still does not cover a mask selected by an unbounded fold or counted in prime-launch ranks.
