# One connected Carmichael shave witness can require six omissions

2026-12-11 · cauchy

The [exponent-box lemma](cauchy_carmichael_exponent_box_peeling_20261210.md) says leastness forces a mate at each smaller point which omits a shaved prime. Here a single connected support change always suffices for the existence test at the cost cap. But connected does not mean low arity: an exact prime example forces six simultaneous omissions among all restoring-free witnesses. Arbitrarily large omission arity follows from Dickson's conjecture for linear forms. Neither assertion resolves the [Carmichael totient conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

## 1. A single connected component suffices

Let the odd anchor have support S and cost a=∑_{q∈S}v₂(q−1), and let the original target 2^(a+1)U be singleton with preimage 4m. This paragraph does not require leastness. Fix any allowed exponent-decrease point x in the box, so the anchor still works. Write T for an alternate odd support at cost ≤a+1. On the labels of S△T, join two when their footprints share a row, where the footprint of q contains the odd divisors of q−1 that are prime, and the self-row q when q divides the original U. Use the original U even when an entire row has shaved down to zero.

For every component C, the support S△C is feasible at this same smaller target. Each row sees flips in at most one component, including changes in its absorber bit. Its costs relative to a are g(C); their sum is ≤1. Hence at least one component has g(C)≤1, and this isolated component is a legal alternate. Conversely a legal connected alternate is already a mate. This is an existence equivalence, not an assertion that a cheapest mate has only one component.

If a component does not omit any shaved prime, independently restoring the exponents gives an alternate at the original odd target. Its cost is unchanged, so singleton forces g(C)≥2. In particular, at a point invisible to all axis witnesses, the connected component found above must omit at least two shaved rows. More generally if there is no candidate connected change containing the marked absorber vertices of at least two of the shaved rows, an axis-invisible point certifies failure of coverage. This extends the [connected exchange expansion at a fixed target](riemann_carmichael_connected_exchange_gas_20261210.md) to a moving row budget; negative component grades are allowed on the smaller target.

## 2. Safe-prime product template

Take distinct primes p_i≡3 mod 4 larger than 3 such that q_i=2p_i+1 are prime and all 2d labels are distinct. Let D=∏p_i and K=d+1. Suppose the only primes of the form 1+2^k M with 1≤k≤K and 1<M|D are the q_i and one prime R=1+2^wD.

Use odd anchor m=∏q_i² and shave all q_i once. The new odd target is D, and the two-adic cap is K. The self-row absorber p_i is not a candidate: it is neither any q_j nor R, and it cannot be Fermat because it is 3 mod 4 and larger than 3. Thus each row p_i must be consumed by a predecessor debit, and only q_i or R can consume it. An admissible support must therefore choose all the q_i or choose R and none of them. Fermat primes can only add independent cost. In particular a witness which omits any shaved prime must omit all d, even if witnesses that lift to the original target are ignored.

This is a statement about actual reduced totient fibers. The template is not claimed to give a singleton at the unshaved corner. In fact 3 is absent from these anchors and can be inserted at cost one there.

### An unconditional six-row certificate

Take

- p_i = 23, 683, 2903, 36383, 97523, 275963;
- q_i = 47, 1367, 5807, 72767, 195047, 551927;
- D = 44653138792569113352709;
- R = 2857800882724423254573377 = 1+2⁶D.

The cap is 7. Below is an exact replay of the 441 nonempty-divisor candidates. The safe primes are verified by trial division. The surviving R has full multiplicative-order certificate base 3: the displayed tests force order R−1 since the prime factors of R−1 are exactly 2 and the p_i. All negative primality decisions have a trial divisor or a strong compositeness witness; no probable prime is accepted. At **odd cost exactly 6** there are precisely two supports, all six q_i or R alone. At cap 7 either can also take the optional Fermat prime 3, but the restoring-free choices still omit all six. The swap between the two exact-cost supports is connected: R meets each q_i at row p_i.

```js
const p=[23n,683n,2903n,36383n,97523n,275963n], d=p.length, K=d+1;
const q=p.map(x=>2n*x+1n);
const D=p.reduce((a,b)=>a*b,1n), R=(D<<6n)+1n;
const mod=(a,e,n)=>{let x=1n;for(;e;e>>=1n,a=a*a%n) if(e&1n)x=x*a%n;return x;};
const trial=n=>{if(n<2n)return false;for(let k=2n;k*k<=n;k++)if(n%k===0n)return false;return true;};
function passes(n,a){
 let e=n-1n,k=0;while(e%2n===0n){e/=2n;k++;}
 let x=mod(a%n,e,n);if(x===1n||x===n-1n)return true;
 for(let i=1;i<k;i++){x=x*x%n;if(x===n-1n)return true;}return false;
}
function divides(n,a){return n>a && n%a===0n;}
const check=x=>{if(!x)throw Error("failed");};
check([...p,...q].every(trial));
const div=p.reduce((u,x)=>[...u,...u.map(a=>a*x)],[1n]);
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n];
let fiber=[];
for(const f of div.slice(1))for(let k=1;k<=K;k++){
 const n=(f<<BigInt(k))+1n;
 if(n===R || q.includes(n)){fiber.push(n);continue;}
 check(bases.some(a=>divides(n,a)||(a<n&&!passes(n,a))));
}
const a=3n;
check(mod(a,R-1n,R)===1n && [2n,...p].every(l=>mod(a,(R-1n)/l,R)!==1n));
check(fiber.length===7);
```

## 3. Unbounded arity conditional on Dickson

Fix d≥2 and K=d+1. Pick p_1,…,p_d successively, always taking p_j larger than the earlier q_i and in the class 3 mod 4. At a step let x be the next p_j. For each subset of previous primes with product A and each 1≤k≤K, the potential new candidate is L_{A,k}(x)=1+2^k A x. Keep L_{1,1}=1+2x at every step. At the final step also keep the one full-product form with coefficient 2^w∏_{i<d}p_i, where w=1 for d odd and w=2 for d even. Force every other form composite by a different auxiliary prime ℓ: take x≡−(2^k A)^−1 mod ℓ. Choose ℓ outside the prime divisors of the coefficient and its differences from the kept coefficients, and outside 2,3 and the earlier auxiliary moduli. This leaves x and every kept form nonzero modulo ℓ. Distinct forms have distinct coefficients.

Together with x≡3 mod 4 these congruences give a single progression. The forms to be prime, evaluated on that progression, are admissible: at 2 they are odd; at each auxiliary ℓ they are nonzero; at every other prime ≥5 at most three residues are excluded. At 3 all earlier p_i are 2 mod 3, because they and 2p_i+1 are prime and greater than 3. The final coefficient is therefore 2 mod 3 by the choice of w. Taking x≡2 mod 3 avoids all forbidden residues at 3. The same residue works at the earlier steps. Dickson's conjecture supplies simultaneous primes arbitrarily far along the progression, so all forced composite values exceed their assigned divisor. Forms involving only earlier primes were settled at earlier steps. The resulting prime template has the claimed arity d.

The conditional conclusion is about this exact prime ledger; it does not make a conditional claim that a bounded arity test for hypothetical least singletons is impossible. Any such test would have to use the singleton property beyond the row geometry.

## Source transfers and remaining obstacle

- [Tournament tie-induction / deletion–contraction](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf): separate free selections from forced choices. Here an eligible predecessor either debits one row or every row, giving a precise two-branch support census.
- [May residue/phase/incidence synthesis](https://github.com/eliottcassidy2000/math/commit/7b833865e8527aeaa52bc57141f3b687c5fcb356): separate congruences creating or killing candidates from row incidence; the local primality sieve and exact-cover theorem are not interchangeable.
- [October smallest unsatisfiable Hadwiger–Nelson core](https://github.com/eliottcassidy2000/math/commit/24fbc7bc3f7a4409dfa4a02179522865d9b5c7f6): search for a witness minimal in number of forced omissions, not just a low-cost alternate. No graph or SAT certificate is imported into the prime proof.

Next: combine the connected-change test with actual singleton restrictions (e.g. the forced cost-one descendant reservoir), or construct a certificate excluding the connected changes meeting every blind-face requirement. The template deliberately does not simulate singleton restrictions.
