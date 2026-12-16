# A Collatz topology barrier: arithmetic reachability is indiscrete on the 3-units

The [horned-sphere tournament comparison](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/alexander-horned-sphere-tournament-cut-blind-loop.md) keeps the intrinsic finite filtration separate from the loops that the ambient complement fills. The matching question here is which topology an arithmetic observation actually induces. This note proves a precise obstruction to descent functions that are continuous in congruence data. It is not a Collatz proof, and does not assert that exotic smooth structures cannot be used in a model carrying additional information.

Use the shortcut map T(n)=n/2 for n even and (3n+1)/2 for n odd. A directed residue edge modulo M is present if at least one positive integer realizes it. Give the residue graph its reachability topology: open sets are closed under passing to reachable vertices. On a transitive tournament this is the chain of terminal sets; on a strongly connected graph it is indiscrete. A tournament tiling can carry much more than the reachability topology, as the horned-sphere comparison shows.

## Exact arithmetic classification

Write M=2^k·3^e·q with gcd(q,6)=1. If e=0 the entire residue graph is strongly connected. If e>0 all the residues prime to 3 form one strong component. For the remaining residues:

- Any vertex nonzero modulo 2^k is a singleton strong component.
- On the remaining vertices (zero modulo 2^k and divisible by 3), strong components are exactly the cycles of multiplication by 2⁻¹ on the odd residue modulo 3^e q. These are not additional copies of the 3-unit component.

Here is a realization proof, not just concatenation of potentially incompatible residue edges. A prescribed residue modulo 2^k fixes exactly the first k parity bits. Every continuation of that word occurs in a nonempty dyadic cylinder; each parity branch maps its cylinder homeomorphically onto all the 2-adic integers after dividing by 2 once. Prescribing a terminal residue modulo 2^k simply appends its k parity bits. The initial odd residue is then imposed by CRT. Every resulting class has arbitrarily large positive representatives, and a prescribed finite orbit segment grows arbitrarily large at all its steps as its representative grows, since the affine slopes are all positive.

On the q-register put f₀(x)=x/2 and f₁(x)=(3x+1)/2. Both are permutations. The two composites f₀f₁ and f₁f₀ have the same slope and differ by −1/4; their quotient gives translation by −1/4, a generator on this register. Inverses of the two permutations can be implemented by positive powers, so between prescribed initial and terminal parity words we can steer the q-register anywhere. For e>0, both parity steps preserve the 3-unit set. Append e odd steps after q-steering; these reset the mod-3^e state to one fixed 3-unit regardless of the input. Then append enough even steps to get the desired 3-unit mod 3^e, since 2 generates the units modulo 3^e (2 has order 6 mod 9 and the order lifts by three at each subsequent power). The two final segments are permutations on q, so steer initially to their inverse image of the desired q-residue. This constructs an actual finite segment between any two specified 3-unit residue cylinders.

An odd step always lands at a 3-unit and no step starting at a 3-unit leaves that set. Thus a cycle outside the 3-unit set must consist solely of even edges. Along a closed chain of L even edges its initial dyadic address a satisfies (2^L−1)a=0 mod 2^k, forcing a=0. At dyadic address zero each even edge within that address acts by 2⁻¹ on the odd residue, and all such transitions have positive representatives. That proves the remaining assertions.

## Why a congruence-continuous descent cannot work

Suppose a real-valued rank is continuous on the positive integers with the profinite topology and nonincreasing along T outside any fixed finite exception set. Take two 3-unit integers x,y. If the two rank values differ, choose disjoint real intervals around them with ordered endpoints and choose congruence neighborhoods realizing those intervals. The construction above yields a finite orbit segment from the lower interval to the higher one, staying entirely above the exception set. This contradicts monotonicity. So the rank is constant on all positive 3-units. The same result holds for the 2-adic topology, since continuity there implies continuity in the finer profinite topology. In fact in the 2-adic topology alone the same construction works between any two positive integers, so the rank is constant everywhere. This no-go applies even without a continuous extension to the completion.

A refinement that keeps actual integer size escapes this obstruction. For example, give the orbit its arithmetic boundary by taking the closure of n↦(n in ℤ₂, actual n) in ℤ₂×(ℕ∪{∞}), where the second factor is the one-point compactification of the discrete positive integers. Each genuine integer is isolated, while the fiber at infinity is all of ℤ₂. The shortcut extends continuously, because T(n)≥n/2 and its first coordinate is the 2-adic map. If τ(n) is the first hit of {1,2}, define V(n)=2^(−τ(n)) and V=0 if there is no hit, including in the boundary fiber. This is continuous without assuming Collatz: if T^t(n)≤2 then n≤2^(t+1), so V(n)≤2/n. Away from {1,2}, V(Tn)=2V(n) exactly. **Strict positivity on every actual integer**, not the existence or continuity of V, is equivalent to Collatz. This locates the missing assertion in a noncongruence model instead of concealing it in a smooth structure.

## The obstruction is sharp: the strict edges have maximum density one third

On the positive integers the source set of strict edges of any such rank is contained in 3ℕ, up to any allowed finite exceptional set. This is sharp pointwise. Put f(n)=0 when 3 does not divide n, and f(n)=2−|n|₂ when 3 divides n. This is continuous in mod-3 and 2-adic data. On a multiple of 3, an even step doubles its 2-adic norm, so strictly decreases f; an odd step sends it to a 3-unit, also strictly decreasing f. On the 3-units it is constant. Thus arithmetic data can give strict progress on *precisely* a set of density 1/3, but once a trajectory leaves that set by an odd step, it cannot use the register again. No bounded single modulus attains all of those strict edges: for n a multiple of 6M, n and its even successor are both zero modulo M.

## The three adjacent pairs

There is an arithmetic ladder through precisely the requested examples: a_j=(7·3^j−1)/2 and b_j=(7·3^j+1)/2. Adjacent rails update by a↦3a+1 and b↦3b−1. The first three pairs are (3,4), (10,11), (31,32); their first strict descent times for the **positive shortcut map on both entries** are (4,1), (1,5), (56,1). The ladder aligns the signed arithmetic, not the descent. The archived [square-sum 31/32 boundary](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/05-knowledge/results/session125_origin32_numeration_20261031/origin_pairs/README.md) keeps another genuinely different mark: the first Hamiltonian cycle uses the hidden 4-to-17 endpoint path in the 31-vertex graph, with new vertex 32 closing it. And the [fixed Collatz square-join (32,32) result](https://github.com/eliottcassidy2000/math/blob/946282321d399e0c2753d7e7677f83cfbb249bd9/research/collatz-third-square-join-exclusion-71-two-parity-fibers.md) is about a reverse-path horizon, not the descent time of integer 32. The three statements share the need for a marked state; the numerical labels do not make the tests interchangeable.

## Replay

The two candidates i and i+M suffice to generate all residue edges from i because T has period 2M modulo M on integers. The replay checks the classification on all moduli through 128 and the six stopping times.

```js
function T(n){return n%2?(3*n+1)/2:n/2;}
function v3(x,e){let h=0;while(h<e&&x%3===0){h++;x/=3;}return h;}
let checked=0;
for(let M=1;M<=128;M++){
 let q=M,d=1,e=0;while(q%2===0){q/=2;d*=2;}let w=q;while(w%3===0){w/=3;e++;}
 const R=Array.from({length:M},(_,i)=>new Uint8Array(M));for(let i=0;i<M;i++){R[i][i]=1;for(const n of [i,i+M])R[i][T(n)%M]=1;}
 for(let k=0;k<M;k++)for(let i=0;i<M;i++)if(R[i][k])for(let j=0;j<M;j++)R[i][j]|=R[k][j];
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){
  let ok=i===j||v3(i,e)===0&&v3(j,e)===0;
  if(!ok&&i%d===0&&j%d===0&&v3(i,e)>0&&v3(j,e)>0){
   let u=i%q;do{if(u===j%q){ok=true;break;}u=(u%2?u+q:u)/2;}while(u!==i%q);
  }
  if(Boolean(R[i][j]&&R[j][i])!==ok)throw Error([M,i,j]);checked++;
 }
}
const a=[3,4,10,11,31,32].map(n=>{let x=T(n),t=1;while(x>=n){x=T(x);t++;}return t;});
if(a.join()!=="4,1,1,5,56,1"||checked!==707264)throw Error([a,checked]);
```
