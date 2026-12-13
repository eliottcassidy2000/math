# Erdős #25: fractional compatible-chain screens

**Restricted theorem.** The [original Erdős #25](https://www.erdosproblems.com/25) and [its formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean) ask for logarithmic density with arbitrary distinct size-activated moduli. Here we prove both densities on a new subclass of the [composite-omission boards](https://github.com/eliottcassidy2000/math/commit/0e9c833fcb5f7838d88fabbbc664c4b098fbfc4f). It combines Fermat's comparable-type face rule with the idea of fractional ownership, but fractionalizes entire subboards rather than individual edges. This also works when no finite number of integral screens suffices, even after reciprocal-summable removal.

## Compatible chain screens

Use disjoint bodies D_j, common core C, and moduli C(D_j/a)r with distinct private prime tags r and omissions a dividing D_j. Allow arbitrary residue translations and activation times T_i>=m_i. A screen is a collection of rules such that any two compatible members of the same body have comparable omissions under divisibility. They do not have to be comparable if their translations conflict.

Suppose there is a probability distribution of screens that includes each rule with probability at least sigma>0. Equivalently, fractional covers by these screens have bounded mass. Then natural and logarithmic density both equal the unactivated survivor Haar measure.

**Proof:** Fix the usual prefix-conditioning modulus P, including the full bodies of prefix rules, their tags, and C. On one accepted class, take a screen and its actual late hits, trimmed in the natural-density case to m_i<=X/rho. Choose one witnessing rule per hit. Write their normalized loads c_i, total alpha, and conditional Haar mass beta of the full, unfiltered tail. Let Z=sum q_i c_i 1_(C_i) as in the [lifted-face argument](https://github.com/eliottcassidy2000/math/commit/24077adfd237b2f5d0f90ee2d8ffdf3d495821ee). The distinct hits in one quotient residue class modulo d have total load at most K_X/d, with K_X tending to 1 at fixed P. In the logarithmic case this holds by the harmonic interval bound and activation at n>=d. In the natural case it holds by spacing and d<=X/rho.

The untouched bodies have disjoint primes, and touched bodies have reduced to private tags. Pay each same-body compatible pair from its larger omission; ties can be ordered arbitrarily. For a payer of omission a the gcd is exactly D_j/a for every such pair, since every compatible paid omission divides a. All paid hits lie on the single residue face of the payer modulo D_j/a. Thus diagonal terms cost at most K_X alpha, the paid terms including both orders at most 2 K_X alpha, and coprime distinct terms at most alpha². Hence alpha²<=beta*(alpha²+3 K_X alpha), which gives alpha<=4 K_X beta since alpha<=K_X. These bounds are uniform over screens, always using the same unfiltered conditional beta.

For each actual late hit of the full system choose a witnessing rule *before* drawing a screen. It is in the screen with probability at least sigma, so the full late mass is at most the mean screened late mass divided by sigma. This works at each finite X, without exchanging a limsup and an infinite color sum. Average over accepted classes. In natural density the discarded rules contribute o(X): tags inject the number of rules with m_i<=X into the primes through X, and an activated modulus above X/rho contributes at most rho+1 hits. Finally let the finite prefix increase; the Haar mass of the tail off that prefix tends to zero, proving the claimed equality in both averaging conventions.

## Strict separation: shift graphs of actual CRT rules

For each m growing without bound, take one body with a type for each ordered pair (i,j), 1<=i<j<=m. The desired compatibility graph is the shift graph: edges between (i,j) and (j,k), i<j<k. Realize it literally by choosing one private body prime per type, omitted only by that type, and one pair prime for each nonedge, retained only by the two endpoints of that nonedge. Prescribe residues 0 and 1 at its two endpoints; prescribe 0 at all retained private body primes, and 0 modulo the common core C=2. CRT gives each type its translated residue on its retained body. A pair of types is compatible exactly on shift edges; every two omissions are incomparable by their private omitted primes. Each type can carry infinitely many fresh tags, with any tag translations. Use disjoint divergent-reciprocal tag pools and reserve the body primes with summable reciprocals so no summable set of removed rules can eliminate a type.

Draw a random bipartition of the m indices, independently and fairly. Keep type (i,j) when i is on the first shore and j on the second. It is impossible to keep both ends of a shift edge, and every type is kept with probability 1/4. Draw such choices for all bodies (even shared fair bits would suffice). This gives a uniform fractional cover of mass 4. In contrast if there were r ordinary colors on a body, let O_i be the set of colors on outgoing pairs (i,j). For every i<j the color of (i,j) belongs to O_i but not O_j, so the m sets are distinct and m<=2^r. Thus the required number of integral screens is unbounded, even after every reciprocal-summable removal. This construction separates the screen hypotheses; it does not resolve arbitrary translated progressions.

## Finite exact check of the screen rule

```js
let tests=0;
for(let m=3;m<=10;m++){
 const E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
 const counts=new Array(E.length).fill(0);
 for(let x=0;x<(1<<m);x++){
  const S=E.map(([i,j],a)=>({i,j,a})).filter(({i,j})=>!(x>>i&1)&&(x>>j&1));
  S.forEach(({a})=>counts[a]++);
  for(const u of S)for(const v of S)if(u.j===v.i)throw Error("conflicting screen");
  tests++;
 }
 if(counts.some(t=>t!==(1<<(m-2))))throw Error("coverage");
}
console.log(tests);
```

The broader open step is to find a bound on actual unscreened late hits on arbitrary modulus systems; this criterion uses the body decomposition and the translated compatibility labels.
