# Erdős #25: countably many anchors, one collective tail guard

The [rational-anchor phase-screen theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/94aa972db8e18a91c6dba5b41df6a25763885653/abstract-concepts/erdos25-rational-anchor-phase-screens.md) handles a finite palette within a board. Earlier [summable translated groups](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_erdos25_summable_anchor_haar_groups_20261210.md) and [weighted affine families](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_weighted_affine_rail_cover_erdos_20261210.md) handle countably many groups by summing their individual budgets. The individual sum can be infinite when many groups occupy the same late region. Charge that region just once.

## Collective screening criterion

Partition a distinct-modulus board into countably many groups, each covered by the rational-anchor phase-screen theorem (in particular, each may have a single rational anchor and no exceptions). Group clocks are at least the modulus. Write A_N for the activated union of groups 1,…,N and U_N for the corresponding Haar union. Write A,U for the full activated and Haar unions.

For an unbounded sequence of N choose a guard G_N that is a finite Boolean combination of periodic charts and affine multiples unions. An affine multiples union is a test bn−a in a union of sets of positive multiples with fixed integers a,b, b>0; on the profinite side use the corresponding divisibility test. The coefficients and the number of component tests may vary with N. Assume that outside a set of upper logarithmic density at most ε_N, every hit from a group beyond N lies either in A_N or in G_N. Then
```
upper_log_density(A) − Haar(U)
   ≤ liminf_N [ Haar(G_N outside U) + ε_N ].
```
If the right side is zero, A has logarithmic density Haar(U). In particular one may use guards of vanishing Haar mass; one may also leave a positive-mass, already covered region inside every guard. There is no summability condition on group masses, guard-modulus reciprocals, or the numbers of late anchors. If guards are decreasing and the errors vanish, it suffices that their limiting intersection has no Haar mass outside U.

**Proof.** Each G_N is approximable, in upper logarithmic symmetric-difference density and Haar measure, by periodic tests, by the rational-anchor pullback lemma and the union bound for finitely many Boolean inputs. Each fixed A_N is approximable from inside by finite original rules: for one group take a finite rule subunion with Haar mass close to the group's mass, and use the equality between both logarithmic densities. Union over the N groups. A finite rule subunion differs from its periodic version only at finitely many points. Thus A_N∪G_N has logarithmic density exactly Haar(U_N∪G_N), without assuming any independence between the group and guard coordinates. The containment yields an upper bound by this quantity plus ε_N, which is at most Haar(U)+Haar(G_N outside U)+ε_N. The lower bound is Haar(U) by finite original-rule approximants. This is a logarithmic assertion, not a natural-density estimate.

Every fixed periodic chart inherits the bound with Haar and density restricted to that chart, by intersecting the same approximants. In the vanishing-Haar-guard case the hypotheses are hereditary: removing any subfamily keeps the same tail guards and each retained anchor group still passes its screen theorem. It follows that **all finite witness-count tiers** then have their Haar logarithmic densities. To see this, retain each rule independently with probability u, for any 0<u<1. Each selected subfamily has the scalar equality; averaging over the choices and using bounded convergence gives convergence of the logarithmic expectations of (1−u)^V to the corresponding Haar expectation of (1−u)^W, where V,W count the original active and Haar witnesses. With the convention t^∞=0 for t<1, these transforms determine the law on the compactified nonnegative integers by uniqueness of power-series coefficients, and all finite threshold sets are clopen there. This uses the same thinning observable as [the escaped-count reduction](https://github.com/eliottcassidy2000/math/commit/07a804dc2a4f85aee75205ccc3e7e3a1d9fcb7de); it does not claim heredity for positive guards already filled by rules that a thinning might delete.

## An infinite first-digit palette with divergent group budget

For i≥1 take 4^i groups on the shell v_2(n)=2i−1. In each group choose a distinct positive integer anchor A_(i,j)≡2^(2i−1) mod 2^(2i). Assign disjoint pools P_(i,j) of odd primes, each with divergent reciprocal sum (partition into finite blocks of inverse-prime mass at least one and distribute the blocks round-robin). Use one physical modulus 2^(2i)p per p in each pool, with residue A_(i,j) modulo it, and activation at the modulus.

Every single group has Haar mass 4^(−i): inside its prescribed 2-adic shell, independent tests of probabilities 1/p fill it up to a Haar-null set. Thus even the sum of the **group** masses diverges (one unit per layer), as does every within-group reciprocal-modulus sum. No finite rational palette can satisfy the summable prime-local screen hypothesis for this board. Choose a group whose integer anchor is not in the palette. Away from the finitely many denominators and primes dividing the nonzero cross-differences of its anchor with a palette anchor, every odd prime in that group is a first-digit exception, regardless of which palette element is assigned. A screen for such a prime must have width at least 1/p, and these costs diverge.

Retain all groups through layer I. Every remaining rule is contained in the single guard 2^(2I+1) | n, of width 2^(−2I−1). No separate charge per late anchor is needed. The certified logarithmic density is the union of alternating 2-adic shells, of exact Haar mass Σ_(i≥1)4^(−i)=1/3. The architecture does not require that the unrestricted board of Erdős #25 admit such a guard, and it does not produce a logarithmic defect.

## Finite replay

For finite tag pools, verifies the divisibility guard and the exact shell-weighted union via CRT (1,395 address checks). The finite groups may be substituted for the infinite pools in any finite CRT check.
```js
const pools=[[[3],[5],[7],[11]],[[13],[17]],[[19]]];
let den=1n,num=0n,mx=0,checks=0;
for(let i=1;i<=pools.length;i++){
 const shell=1<<(2*i),ps=pools[i-1].flat(),P=ps.reduce((x,p)=>x*p,1);
 const marks=pools[i-1].map((_,j)=>shell*j+shell/2);
 let observed=0;
 for(let n=shell/2;n<shell*P;n+=shell){
  const hit=pools[i-1].some((bank,j)=>bank.some(p=>(n-marks[j])%p===0));
  if(hit){if(n%(shell/2)!==0)throw Error('guard');observed++;}
  checks++;
 }
 const expected=P-ps.reduce((x,p)=>x*(p-1),1);
 if(observed!==expected)throw Error('CRT');
 const w=BigInt(shell*P);
 num=num*w+BigInt(expected)*den;den*=w;
 mx=Math.max(mx,shell/2);
}
if(3n*num>=den)throw Error('finite shell sum');
console.log({checks,mx});
```
