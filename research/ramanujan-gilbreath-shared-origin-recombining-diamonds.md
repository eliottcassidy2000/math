# Recombining diamonds give a large shared-origin fixed-limit family

A [sparse-fork construction](https://github.com/eliottcassidy2000/math/blob/0dcbcc7c1bf254395a9c90eb839364b59093dddb/research/heraclitus_gilbreath_fixed_limit_shared_prime_omission_tree.md) can protect one prime-omission bank for the union of continuum many gap tapes. Forks need not be sparse. Make the alternatives **rejoin at the same actual offset after two blocks**. The old histories remain distinct, but no longer need separate continuations.

**Theorem.** Fix a dyadic width b≥8, a compatible positive even ratio C,K (every prime dividing K divides C), a legal initial alternating–full pair on letters 1 and 5 with 3 not dividing C, and any prescribed continuation of full and even-site alternating masks. Let L be strictly above this schedule's normalized minimum. For every fixed γ>0 there is a family of gap tapes of that same schedule and same limit L, with the following three properties:

- The union of all their addresses misses one common residue at every prime.
- After one finite common prefix, the family has exactly floor(j^γ) alternatives in each two-block diamond beginning at block j, for all sufficiently large j of the relevant parity. These choices are independent from diamond to diamond. Thus the logarithm of the number of distinct length-N prefixes in this family is (γ/2)N log N + O(N).
- Every mark lies within O(j^B) below L·2^j for some fixed B depending on b and γ. The cumulative union of all offsets seen through block j has only O(j^(γ+1)) addresses, despite the number of histories.

These are wheel-admissible synthetic tapes, not consecutive-prime realizations or a common integer translate that is prime at every address.

## Proof

Use the [prescribed-schedule extension and small-wheel invariant](https://github.com/eliottcassidy2000/math/blob/e294f430ba457810a8a1a991fecf077ca5259156/research/gilbreath-infinite-extension-any-prescribed-full-alternating-schedule.md). Above its endpoint, enter a band at a late stage with deficit proportional to j^B, as in the [fixed-limit tube proof](https://github.com/eliottcassidy2000/math/blob/b61a357e4cb0e017bd403156be0b9dd2aaaeed70/research/ramanujan-gilbreath-doubling-trains-fixed-limit-many-masks.md). Use the interval [L·2^j−3j^B/2,L·2^j−j^B] for block j. Every point of the next interval exceeds twice every point of the preceding interval for large j. Therefore the future first-hit test does not require a unique previous last mark at a recombined seam.

Proceed two blocks at a time. At the start of a diamond all histories share the same endpoint x. Introduce all primes up to a deterministic ceiling Z that bounds the number of cumulative old and proposed addresses (a large constant times j^(γ+1) suffices). A prime newly introduced is larger than the previous ceiling, hence larger than the old union's number of addresses. Choose one omitted residue for that prime in the old union. Keep all old omissions unchanged. At every prime in the bank, each planned branch must retain this same omission.

Choose one pair of **baseline** marks E,F in the middle third of their respective intervals, using the ordinary one-block sieve twice with the common omissions, including the enlarged prime bank. The threshold Z is polynomial in j and the interval length has exponent B, so this is possible by the same fundamental lemma for B sufficiently large. Every small-wheel witness at the current endpoint is valid because at least one predecessor is a legal tape ending there. Choose the baseline marks from the usual fixed arithmetic progressions for their masks.

Let u and v count the marked entries in the two blocks: each is either b or b/2. Replace the baseline pair by
```
(E+v Δ, F−u Δ).
```
The total advance of the two blocks does not change, because u(vΔ)+v(−uΔ)=0. The filler advances do not depend on the marks. Use an interval of positive Δ of length a small fixed multiple of j^B so that both marks stay inside their tubes. Force Δ to be divisible by a fixed modulus containing both baseline progression steps and every prime ≤2b. These primes are frozen by the perturbation.

Every new offset in the two perturbed blocks is affine in Δ, and at Δ=0 the baseline avoids each protected residue. For primes above 2b not dividing the fixed modulus, at most 2b forbidden classes remain, none exhausting the wheel. At primes dividing the modulus nothing changes. Applying the same [fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) in dimension 2b gives at least a constant times j^B/(log j)^(2b) safe choices. Indeed use level D=Z^s with fixed sufficiently large s, the remainder is O(D (log D)^(2b−1)) by the squarefree CRT intersection bound, and V(Z) is bounded below by a constant times (log Z)^(-2b). It suffices to take B>(γ+1)(s+2)+γ+2, which more than covers both baseline choices and the required count. Choose floor(j^γ) distinct positive values of Δ, using exactly the same omitted residue at each prime for every choice.

The diamond adds at most 2b·floor(j^γ) new addresses to the entire union, not that number times the previous histories. All its exits share the endpoint, so iterate. In the infinite union any given prime eventually enters the bank, receives an omission valid for the entire past, and never loses it. All finite histories extend inside the band, so their limits are L. Multiplying the numbers of independently chosen perturbations gives the stated prefix entropy. At an odd final block the extra partial-diamond factor changes the logarithm by only O(log N). Distinct perturbations change the next mark, so there is no overcount of histories.

A minimal numerical sanity check: for mixed widths the displacements are uE+(b−u)C and vF+(b−v)C, not uE and vF alone. The following verifies exact integer mergers for both masks and every pair of mask types through width 128.
```js
for(let b=8;b<=128;b*=2)for(const a of [false,true])for(const c of [false,true]){
 const block=(X,A)=>Array.from({length:b},(_,i)=>(A&&i%2)?10:X);
 const sum=A=>A.reduce((x,y)=>x+y,0),u=a?b/2:b,v=c?b/2:b;
 for(let d of [1,120,840]){
  const l=[...block(100000,a),...block(250000,c)];
  const r=[...block(100000+v*d,a),...block(250000-u*d,c)];
  if(l[0]===r[0]||sum(l)!==sum(r))throw Error([b,a,c,d]);
 }
}
```

The older [Gilbreath archive](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/05-knowledge/results/forest_20260926_gilbreath.md) distinguishes metric addresses from left traces. This proof retains a precise metric endpoint, like the [two-branch common-origin check](https://github.com/eliottcassidy2000/math/blob/0d92ccb654518d444c3445776ccceb10fd2553dc/research/gilbreath-third-mask-two-possible-continuations-shared-origin.md), but deliberately arranges for the distinct branches to have the same full advance.
