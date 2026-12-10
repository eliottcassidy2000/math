# Every sufficiently large exact tournament order supports the mixed modular bank

Let e≥0 and m≥1 be odd. Every residue modulo 2^e m that is odd when e>0 is the Hamilton-path count of a strong tournament of **each** prescribed vertex order

    N ≥ C ((e+1)^2+(e+1)log(2m)),

for an absolute constant C. In particular for each fixed dyadic precision the order threshold is logarithmic in the odd part. This prescribes the exact **number of vertices**, not just the number of interleaved letters (which can have different vertex costs). It does not prescribe the absolute integer count.

This combines [Nemenyi's bit compiler and dyadic freeze](https://github.com/eliottcassidy2000/math/blob/6a466067e7ffa50cabafa26c8557e91b62360d4b/05-knowledge/results/chan_pak_all_moduli_dyadic_freeze_and_odd_word_coverage_20261210.md) with a new fixed-cost comparison argument. It matches the order of the recent at-most-size bound while requiring **every sufficiently large order**. Its odd-only specialization uses the safe alphabet from [the all-odd logarithmic theorem](https://github.com/eliottcassidy2000/math/blob/58b7258a4162c1ce3f48b8e1fa550567d9a4cde2/05-knowledge/results/cauchy_chan_pak_all_odd_moduli_logarithmic_witness_20261210.md), rather than relying on [exact word-length mixing for the unequal-cost letters](https://github.com/eliottcassidy2000/math/blob/c4182f42d903ab799a51c5673ec8ad921e283106/05-knowledge/results/hadamard_interleaved_all_odd_moduli_20261210.md) to give an exact vertex count.

## Equal-multiset positive comparisons

Work in the free group on A,B. A signed word is **balanced** here if its net A count and net B count are both zero. For any finite list of balanced words, one can conjugate the entire list by one common word and express each resulting word as a product of comparisons u⁻¹v, with u,v positive and with identical letter counts. Moreover all endpoints of all comparisons can be made to have one common letter-count vector (a,b) with a+b even. If the list size is fixed and original words have length at most L, the total number of comparison occurrences and a+b are both O(L+1).

To prove this, regard a word's prefixes as the exponent walk in Z². Replace each word W by Z⁻¹WZ for a positive Z=A^hB^k, choosing h,k large enough that the entire closed walk stays in the nonpositive quadrant. Both h,k are O(L+1); choose h+k even. For every visited lattice point p, pick a positive monotone path T_p from p to the origin. For a positive edge p→q=p+e_i labeled X, form T_p⁻¹(XT_q). Both endpoints are positive with the same counts, since both are paths from p to zero. A negative edge gives the inverse of such a comparison. Multiplying the edge factors in order telescopes to the original conjugated word (T_0 is empty). Every T_p has length O(L+1). Finally pad both endpoints of each comparison by the same positive word on the **left** so every endpoint has the same global counts (a,b); choose an extra letter if necessary to make a+b even. Common left padding cancels in u⁻¹v. This is stronger than matching total number of letters: all endpoints have the same physical vertex cost.

## The positive block engine

Choose s≥max(3,e−1), s≡3 mod 6, with s=O(e+1), and take the two interleaved letters
    A=[[1,2],[2^(s+1),2^(s+1)]],
    B=[[1,2],[2^(s+2),2^(s+2)]].
These are two singleton grafts followed by transitive suffixes of size s and s+1. Their weights (new vertices) are w=s+2 and w+1. They are invertible modulo every odd m; at 2 they preserve D and U≡0 if that freeze holds modulo 2^e. The final singleton is strong and reads D+U.

Euler's [uniform balanced-shear identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796945581309619) supplies the fixed integral shears L(3), U(3) as balanced words of **bounded signed length independent of s**. Here are the identities in the physical coordinates. Put D₀=diag(2,1), projectively (BA⁻¹)⁻¹. Then A⁻¹D₀A=[[0,−2],[1,3]] is independent of s. Thus S=D₀⁻¹A⁻¹D₀A=[[0,−1],[1,3]] and T=SD₀S⁻¹=[[1,0],[3,2]]. The commutator [D₀,T] is L(−3/2); conjugate it by D₀⁻¹ and invert to obtain L(3). Then L(3)S=[[0,−1],[1,0]] conjugates L(−3) into U(3). Replacing D₀ by its actual rational letter expression only changes it and T by scalars, which cancel in the displayed ratios and conjugations. The formal A and B exponent sums of S, the commutator, and the two resulting shears vanish separately. Every fixed word in Γ=⟨L(3),U(3)⟩ therefore has a bounded balanced description independent of s.

Put g=gcd(9,m), and use the fixed group Γ₀=ker(Γ→SL₂(Z/9Z)). The [all-odd calculation](https://github.com/eliottcassidy2000/math/blob/58b7258a4162c1ce3f48b8e1fa550567d9a4cde2/05-knowledge/results/cauchy_chan_pak_all_odd_moduli_logarithmic_witness_20261210.md) applies unchanged to these two shears: their powers give both shear parameters in 3R, so the image of Γ₀ is exactly the special-linear kernel at level g. It is transitive inside each primitive-column fiber modulo g. Choose a fixed finite symmetric generating set for Γ₀. The group is Zariski dense; by [Bourgain–Varjú](https://arxiv.org/abs/1006.3365) its generators give a uniform Poincaré inequality within those fibers.

To connect the base fibers on a fixed ternary rail, use C=[A,B] and ACA⁻¹, also balanced. Modulo 9 these are the same for every allowed s; their matrices are [[3,5],[7,0]] and [[6,8],[1,6]]. They act transitively on the 36 lifts of the four nonzero axes states and separately on the 36 lifts of the four off-axis states, by the small exact orbit check below. This descends mod 3. The case g=1 has no base restriction. A and B swap the two rails at 3, so any even-length positive block and any even-length conjugator preserve both rails.

Apply the comparison lemma to the chosen integral generators plus C and ACA⁻¹, with one even conjugator Z for all. Conjugation preserves the same uniform Poincaré inequality: it is a permutation of each rail, permuting its base fibers. The conjugated congruence group still moves within each fiber; the two conjugated commutators are still transitive on the fixed finite quotient of each rail. More explicitly, decompose a function into its fiber means and within-fiber fluctuations. The integral subgroup controls the latter, and the fixed two base moves control the former. The decomposition is orthogonal and invariant under these comparison generators, so their combined gap is uniform on mean-zero functions on either rail (or the whole primitive orbit if 3∤m).

Make the block alphabet a **list** of all positive comparison endpoints, with repetitions, one copy of each of the two endpoints for every comparison occurrence. All endpoints have the same exact physical cost W=wa+(w+1)b=O(s+1) and even letter length. Let t=O(1) be the number of comparison occurrences (both the original list size and its signed lengths are bounded independently of s), and P the average permutation operator over the 2t endpoints. For f on the rail put V(f)=||f||²−||Pf||². The variance identity reads Σ_z ||zf−Pf||²=2t V(f), with z running over the endpoint list. For each comparison ||u⁻¹vf−f||²=||vf−uf||²≤2||vf−Pf||²+2||uf−Pf||². Thus summing over the list of occurrences costs at most 4t V(f). Inverse comparisons have the same displacement norm. Telescoping each comparison product and applying Cauchy multiplies its squared energy by at most t. The uniform Poincaré inequality therefore gives

    ||Pf||² ≤ (1−c) ||f||²

on mean-zero vectors, for an absolute c>0. Since the state space has at most m² points, O(log(2m)) independent positive blocks make every point on the chosen rail have positive probability from any start on it. Each block has the same exact cost W. No signed letters are used in the emitted witness.

## Exact vertex order and dyadic prefix

For e≥1 use Nemenyi's literal O((e+1)^2)-vertex prefix, yielding D equal to the requested dyadic residue, U≡0 mod 2^e, and a primitive pair modulo every odd m. For e=0 use the rooted transitive triple. Reserve the final singleton and let J be the remaining desired vertex cost after the prefix. Choose a bounded padding word so its weight is J mod W and its parity puts the state on the off-axis rail mod 3 if needed. This is always possible: even padding words AA and AB have respective weights 2w and 2w+1, which are coprime; every integer above their Frobenius bound is a nonnegative combination of these weights. To demand odd parity, prepend one extra A and use the same two even padding words. In either case choose a representative of the required cost residue of size O(w²+W)=O((e+1)^2). Padding preserves the dyadic freeze and the odd-bank primitivity.

Use exactly the remaining (J−padding cost)/W blocks. The N threshold ensures this is at least the stated mixing bound. On the nonzero off-axis mod-3 rail, D+U takes all three residues; select the mod-3 type giving the requested scalar, then lift its primitive pair at 3, and use (r−1,1) at the other primes by CRT. If m=1 no odd correction is required and the same exact padding/block count works. The final singleton makes the tournament strong at the prescribed order. This proves the theorem.

## Replay and archive connections

The finite mod-9 check (above it the proof uses an actual congruence gap, not extrapolation):
```js
const G=[[3,5,7,0],[6,8,1,6]];
for(const v of [[1,0],[1,1]]){
 const Q=[v],seen=new Set([v.join()]);
 for(let i=0;i<Q.length;i++)for(const [a,b,c,d] of G){
  const [x,y]=Q[i],u=[(a*x+b*y)%9,(c*x+d*y)%9];
  if(!seen.has(u.join())){seen.add(u.join());Q.push(u);}
 }
 if(Q.length!==36||Q.some(([x,y])=>((x*y)%3===0)!==(v[0]*v[1]===0)))throw Error(v);
}
```

- [July degree-graded Keller monoid](https://github.com/eliottcassidy2000/math/commit/d2bee2ec9f1f57372690ab83981bd1985184f40b) suggested comparing the actual grading under composition. Here it is the separate A and B counts, not just the number of letters.
- [October weight-graded tournament loop audit](https://github.com/eliottcassidy2000/math/commit/62e239388dcc8c0da7c4eb8ac0bf8eeab412066e) suggested retaining a decomposition before taking variance. Here the proof treats the finite rail and the within-fiber fluctuations as separate invariant spaces.
- [November Berggren depth vs two-hub length](https://github.com/eliottcassidy2000/math/commit/af7c36b9e966d261aa7d0f75bdc620a0abd85cb9) suggested testing the size grading that the physical witness actually pays. The final integer padding is essential to remove all order residues, even when the state mixes per block.
