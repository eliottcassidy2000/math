# Erdős #25: shared effective denominators across unequal physical fibers

Combine [ramified affine reduction](erdos25_ramified_frame_effective_denominator_erdos_20261211.md) and [fractional multiplication of grouped numerator phases](gauss_erdos25_grouped_denominator_fractional_dilation_20261211.md). Two frames do **not** need the same physical modulus or the same rational slope to share a denominator bill. They only need the same reduced affine step. A weighted residue constraint accounts for folding many physical classes into one normalized residue.

## The criterion

Within a group, frame j has original rational 0≤u_j/v_j<1 reduced, a physical residue n≡r_j mod Q_j, and
    g_j=gcd(v_j r_j−u_j,v_j Q_j),
    A=v_j Q_j/g_j,       b_j=(v_j r_j−u_j)/g_j mod A.
The effective A is common to the group. A rule reads d|(v_j n−u_j)/g_j with (d,A)=1 inside its physical residue class, and has finite activation threshold at least its physical modulus Q_j d. Allow countably many frames in one group provided Σ_j 1/Q_j<∞. Let δ be the Haar measure of the centered union of multiples of their normalized moduli d, irrespective of frame.

Define c_b=Σ_(j:b_j=b) 1/Q_j. For multiplier k in 1,…,A and product residue a mod A put
    m(k,a)=max { c_b : kb=a mod A },
where empty or unused classes have c_b=0. Let β be the maximum of Σ_k w_k/k over w_k≥0 with
    Σ_k w_k m(k,a)≤1  for every a mod A.
Then the sufficient logarithmic-density criterion, for countably many groups, is
    Σ_groups (A/β) δ <∞.
The limiting density equals the Haar union of the unactivated rules. The same result holds after intersection with a fixed residue cylinder, with ambient normalization. This is a structured [Erdős #25](https://www.erdosproblems.com/25) theorem, not an unrestricted one.

## Why the load is a maximum, and why activation still controls A

At a physical hit let z=(v_j n−u_j)/g_j>0. Weight 1/n is at most A/(Q_j z), since v_j n≥g_j z. For fixed z and chart j there is at most one physical hit. The combined preimage mass is at most c_(z mod A) before the factor A/z. Multiply z by k with weight w_k and retain divisor membership. For a fixed product z′ and k there is exactly one possible z=z′/k, so the preimage mass is controlled by the *maximum* normalized residue load among all compatible residues, not their sum. The LP makes total load at each actual product at most one. Also z≤An, so z′≤A²X through horizon X. The centered harmonic estimate therefore gives
    physical harmonic mass through X ≤ (A/β) H_(A²X) δ.
The ordinary, single-ramified, and same-Q disjoint-numerator cases recover their previous discounts. For a fixed group with infinitely many frames, one multiplier gives β≥1/max_b c_b. Applying this to a tail of frames bounds its limiting upper harmonic mass by A Σ_tail 1/Q_j, which tends to zero. Finite-head convergence thus gives the fixed group exact logarithmic density and its local version, using the single-fiber theorem, and also μ(unactivated group)≤(A/β)δ.

There is a useful cancellation of the physical scale in the global tail. If some row of frame j contributes by X, Q_j d≤X gives δ≥Q_j/X. For each k the constraint at a=k b_j gives w_k≤Q_j, hence β≤Q_j H_A. Thus (A/β)δ≥A/(XH_A). A tail group with bill below one can only contribute if A<X² (for X≥4), using the elementary monotonicity of A/H_A. Its H_(A²X) is at most 1+5 log X. Summability controls both the harmonic and the Haar tails. The extra cylinder restriction can use the ambient bound unchanged.

## Example: a saving even after each frame has been correctly reduced

For each i choose a prime A_i in (2^(i+2),2^(i+3)), and use one physical frame for each b=1,…,A_i−1. Take v=1,u=0, and g_b=A_i for odd b and g_b=2A_i for even b. Prescribe
    Q_b=A_i g_b,       r_b=b g_b.
Then the effective step is A_i in every chart, but the physical moduli differ by a factor of two. Use normalized d running over disjoint reciprocal-divergent banks of odd primes, all outside the selected A_i. Partitioning prime harmonic mass into finite blocks assigned repeatedly to each of the countably many indices constructs these banks. All physical moduli Q_b d are distinct: A_i² distinguishes groups and the residual prime and factor of 2 distinguish rows within a group. Each centered width is one, so each single-chart width is 1/Q_b and the combined centered width is δ=1.

Separate reduced bills sum per group to order 1/H_(A_i), so their total diverges. But c_b≤1/A_i² and the single multiplier with w_1=A_i² already gives a group bill at most 1/A_i, summable. Thus the shared effective scale, rather than any further improvement of the individual denominator reduction, proves the existence of logarithmic density here. The reciprocal physical-modulus sum also diverges.


## Sharper certificate: multipliers keyed by the normalized residue

[Shannon's independently weighted unramified packing](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c) extends to the same ramified, unequal-Q model. Use numbers w_(b,k)≥0, maximize β, and impose
    Σ_k w_(b,k)/k ≥ β c_b                  for every used residue b,
    Σ_k max_(b:kb=a) w_(b,k) ≤ 1           for each target residue a.
An empty maximum is zero. Taking w_(b,k)=c_b w_k recovers the previous bound. For a fixed product z′ and k there is only one possible weighted residue, that of z′/k, so the second condition is a valid total load bound even at ramified multipliers. The first condition covers the original preimage weight on every z individually. It gives the same harmonic inequality with the improved β. Finally all w_(b,k)≤1, so β c_b≤H_A and the activation argument is unchanged. When A is prime and k≠A there is a unique contributing b at each nonzero target, giving an ordinary capacity allocation. For k=A the contribution is a maximum at target zero, because an actual quotient z′/A still has only one residue, regardless of how many fibers meet modulo A.

Replay: 144 mixed-Q groups and 11,486 exact weighted dilation placements. Residue loads and integer image weights are checked exactly; the harmonic inequality is also sanity-checked numerically.

<details><summary>Node.js replay</summary>

```js
const assert=require("node:assert/strict");
const H=n=>Array.from({length:n},(_,i)=>1/(i+1)).reduce((a,b)=>a+b,0);
const gcd=(a,b)=>b?gcd(b,a%b):a;
let groups=0,images=0;
for(let A=2;A<=13;A++)for(let j=0;j<12;j++){
 const bs=Array.from({length:A-1},(_,i)=>i+1).filter(b=>gcd(b,A)===1);
 const frames=bs.flatMap(b=>[1,2,3].filter(g=>(A*b+g+j)%3!==0).map(g=>({b,g,Q:A*g,mods:[2,3,5,7].filter(m=>gcd(A,m)===1&&(g*m+b+j)%5<2)})));
 const S=[...new Set(frames.map(f=>f.b))],L=6*A;
 const c=b=>frames.filter(f=>f.b===b).reduce((s,f)=>s+L/f.Q,0);
 const C=Math.max(...S.map(c)),used=new Set,R=[];
 for(let r=1;r<=A;r++){const E=S.map(b=>r*b%A);if(E.every(z=>!used.has(z))){R.push(r);E.forEach(z=>used.add(z));}}
 const all=[...new Set(frames.flatMap(f=>f.mods))];if(!all.length)continue;
 const l=all.reduce((a,b)=>a*b/gcd(a,b),1);
 const delta=Array.from({length:l},(_,n)=>+all.some(m=>n%m===0)).reduce((a,b)=>a+b,0)/l;
 const X=180+j;
 const M=new Map();let bill=0;
 for(const f of frames)for(let n=f.g*f.b;n<=X;n+=f.Q){
  const z=n/f.g;if(!f.mods.some(m=>n>=f.Q*m&&z%m===0))continue;
  bill+=1/n;for(const r of R){const y=r*z;M.set(y,(M.get(y)||0)+L/f.Q);assert.ok(all.some(m=>y%m===0));images++;}
 }
 assert.ok(Array.from(M.values()).every(z=>z<=C));
 const beta=L/C*R.reduce((s,r)=>s+1/r,0);
 assert.ok(bill<=A/beta*H(A*A*X)*delta+1e-10);groups++;
}
console.log({groups,images});
```
</details>
