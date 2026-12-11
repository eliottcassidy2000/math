# Natural density for unbounded-depth critical CRT trees

**PROVED.** Extend the [compatible gcd-branching model](erdos25_bounded_gcd_branching_natural_density_erdos_20261211.md). Consider a countable rooted tree. Give every nonroot node v an integer factor b_v≥2, all pairwise coprime, and one residue modulo b_v. Let q_v be the product of factors along its route and a_v the resulting CRT residue. Mark terminal nodes, and let the activated union consist of positive n in at least one marked class a_v mod q_v with n≥q_v (or consistently n>q_v). The tree may have arbitrary depth and arbitrarily many children per node.

Suppose at each node v of depth d,

    ∑_(children u of v) 1/b_u ≤ 1+η_d,     η_d≥0,   ∑_d η_d<∞.

Then the activated union, and hence its avoidance set, has a natural density equal to its profinite Haar probability before activation. Truncating to marked nodes of depth at most h changes this density by O(1/h), with constants depending only on the η profile. In the critical case η_d=0 one may use the explicit 4/(h+4) bound. This result does not assert natural density for unrestricted incompatible systems, or for all unbounded-depth CRT trees.

## Arithmetic squeeze

The total sum of 1/q_v on each fixed depth is at most K=∏_d(1+η_d)<∞, because summing over children multiplies the parent mass by at most 1+η_d. Consequently any collection of vertices confined to finitely many depths has an activated union with natural density equal to its Haar union. To see this, take a finite subcollection (whose finite thresholds cannot affect density) and discard the rest. Each active class with q_v≤X hits at most 2X/q_v integers up to X; if q_v>X it cannot hit. This bounds the upper density of the tail by twice its summable mass; its Haar tail is bounded by the same sum without the factor two.

A marked leaf below depth h cannot hit before its depth-h ancestor activates. Squeeze the full activated union between the depth-≤h marked union and that union plus all activated depth-h vertices. Both bounds have natural densities by the preceding argument, and their density difference is bounded by the Haar probability that some compatible route reaches depth h. It remains to make this probability tend to zero. Bounding it by the sum of masses at that depth would not work in the critical case.

## Critical survival is extinct

With a Haar input, conditioned on reaching a vertex, the child edges and their descendant subtrees are mutually independent because their factors are disjoint. Let U_d be the supremum over vertices of depth d of the conditional probability of a compatible continuation to depth h, so U_h≤1. Set M_d=1+η_d. Writing w=1/b≤1/2, concavity gives log(1−w x)≥2w log(1−x/2), also at x=1. Thus

    U_d ≤ 1−(1−U_(d+1)/2)^(2M_d).

For M_d=1 this is U_(d+1)−U_(d+1)²/4. Taking reciprocals at each step gives U₀≤4/(h+4). For general M, uniform Taylor curvature on 0≤x≤1 gives 1−(1−x/2)^(2M_d)≤M_d x−c x² for some c>0 depending on sup M_d. More explicitly the magnitude of the second derivative is at least 2^(−2 sup M_d+2)/2. Put P_d=∏_(i<d)M_i and V_d=P_d U_d; then V_d≤V_(d+1)−(c/K²)V_(d+1)². If V_d>0, reciprocals gain at least c/K² in each step; if V_d=0 the desired bound is immediate. Hence U₀≤K²/(ch), proving the density squeeze. No bound on the achievable compatible gcd of two leaves is needed.

The 1/h survival scale cannot be improved uniformly within the critical class. Build levels with finitely many fresh distinct primes per vertex and total child reciprocal weight between 1−(d+2)^(−2) and 1 at every depth d, possible since prime reciprocals diverge and arbitrarily small terms remain. For the Haar number Z_h of reached vertices at level h, E Z_h is bounded below by ∏_(d≥0)(1−(d+2)^(−2))>0 and above by 1. Conditional on the previous level the sum of independent child counts has variance at most its mean and conditional mean at most Z_(h−1). Thus E Z_h²≤1+h, and Cauchy–Schwarz gives P(Z_h>0) bounded below by a positive constant times 1/(h+1). Finite truncations of this construction give the same sharp survival scale. This sharpness concerns the approximation method, not the existence of slower convergence for any particular avoidance set.

There is a separate geometric distinction: the same locally finite tree can have **positive** one-dimensional prefix-boundary content even though Haar survival to depth h tends to zero. Give its path space the probability measure that chooses each child u with probability (1/b_u) divided by the sum of the child weights. For the critical example above, every prefix cylinder at v then has probability at most C/q_v, where C is the finite reciprocal of the lower product of the per-level sums. Any prefix cover of all rays must therefore have total reciprocal modulus at least 1/C. To produce genuine activated marked leaves as well, take the construction on a single infinite root branch and attach a separate finite marked branch, with disjoint factors and total root child mass ≤1. This keeps the positive boundary content on the infinite component. Thus an extinction criterion can be strictly broader than requiring the ray boundary to have zero reciprocal covering cost. The two masses measure different things.

**Dictionary.** The retained coordinates are hereditary residue marks and the conditional child mass, not merely gcd sizes. CRT exposure is a literal independent-edge branching process under Haar input. Activation turns a depth boundary into a one-sided bound for positive integer counts. Survival at a fixed depth is a different observable from eventual hits of designated leaves; no claim about arbitrary tournament reachability follows.

## Small exact replay (Node.js)

```js
let hits=0;const L=2*3*5*7*11*13;
for(let n=0;n<L;n++){
 const l=n%2===1&&(n%5===3||n%7===4);
 const r=n%3===2&&(n%11===5||n%13===7);
 if(l||r)hits++;
}
const left=5+7-1,right=11+13-1;
const predicted=L-(2*5*7-left)*(3*11*13-right);
if(hits!==predicted)throw Error("CRT survival");
let u=1;
for(let h=1;h<=10000;h++){
 u=u-u*u/4;
 if(u>4/(h+4)+1e-14)throw Error("survival bound");
}
console.log({L,hits,survival:hits/L,criticalEnvelopeAt10000:u});
```
