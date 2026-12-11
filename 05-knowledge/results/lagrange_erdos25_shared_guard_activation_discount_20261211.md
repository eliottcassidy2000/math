# Erdős #25: charge a shared separator once, at activation

**PROVED:** an exact harmonic startup bound for a batch of first-owner rows with a common absolute residue guard, and sufficient criteria for logarithmic and natural density. **FINITE-EXACT:** replay below. This is conditional on finding the shared guards in the actual family. [Unrestricted Erdős #25](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean) remains open.

The row-by-row route is the [occupancy criterion](erdos25_overlapping_exclusions_occupancy_sieve_erdos_20261211.md), sharpened by [activated separator load](erdos25_separator_load_conditional_occupancy_erdos_20261211.md). The closest related cutoff discount is the [first-owner harmonic maximum](erdos25_first_owner_delayed_harmonic_maximal_erdos_20261211.md), which uses random block phases and exact periods. Here the guard is specified in the common absolute integer coordinate; there is no phase averaging and its full period need not be used.

## 1. A batch and its gate

Take distinct moduli m with residues 0≤r_m<m. A rule contributes only at n≥m. If an integer lies in any matching active residue class, the least matching modulus is active too. The first-owner sets are disjoint.

Choose a finite batch J with smallest modulus M. Assume every owner in J lies on a common gate n=a+qk, 0≤a<q, with q≤M; for example, q divides all batch moduli and all their residues are a modulo q. Put K=⌈(M−a)/q⌉≥1. It is enough to give **one** guard set G of quotient positions k such that every integer owned by a member of J has k∈G. The guard need not describe the exact union of first owners. In particular it can be taken as the avoidance mask of any fixed bank of original rules strictly earlier than M, restricted to the gate. Any additional conditions can only decrease the owned count.

Suppose that for every quotient interval I beginning at K, its guard count is at most B|I|+E, with 0≤B≤1 and E a nonnegative integer. One can instead assume this for all integer intervals, as the separator certificate does. Then for every X≥M,

    Σ_(n≤X owned by J) 1/n
      ≤ B Σ_(K≤k≤⌊(X−a)/q⌋) 1/(a+qk)
        + Σ_(K≤k<K+E) 1/(a+qk).                                (1)

Thus the entire batch pays bulk at most (B/q)H_X and startup at most H(M,E,q), where

    H(M,E,q) := Σ_(0≤h<E) 1/(a+qK+qh)
             ≤ min(E/M, 1/M + log(1+qE/M)/q)       (E≥1).       (2)

The startup is zero for E=0. It is charged once, not once per owner. In the late regime qE≪M it is at most E/M, versus a row-by-row logarithmic startup that does not see the common activation point.

**Proof.** In the initial r gate slots at or after K the cumulative count is at most Br+min(E,r), since there is at most one owner per integer. Summation by parts with the decreasing weights w_r=1/(a+q(K+r−1)) bounds the weighted sum by the contribution from that cumulative envelope. The increment of min(E,r) is exactly the indicator of the first E slots; this proves (1). The first bound in (2) uses a+qK≥M, and the second sums the first weight plus the integral of the decreasing reciprocal. The cutoff dependence is sharp for a general interval envelope: with B=0 and exactly the first E gate slots marked, the error term in (1) is attained. This last tight example is for the envelope inequality, not a claim that a first-owner batch can force every startup slot.

## 2. Infinite systems

Partition the system into finite batches J_j (singleton fallbacks are allowed). Write B_j,q_j,E_j,M_j for their parameters and H_j for (2)'s exact startup sum. The conditions

    Σ_j B_j/q_j < ∞,       Σ_(j:M_j≤X) H_j = o(log X)              (3)

imply logarithmic density of the activated union and of its complement, equal to the limit of the finite-prefix periodic densities. In fact apply (1) to the batches past any fixed index, then divide by H_X and take limsup. The first term is at most the summable bulk tail, and the second is o(1). The finite retained batches consist of only finitely many original owners, whose union of owned sets is eventually periodic (each owner has finitely many predecessors). As the retained batches exhaust the rules, the union of those periodic owner sets exhausts the unactivated union up to its finite activation exceptions for each retained owner. The retained widths therefore converge to the ordinary finite-prefix Haar limit.

There is also a **natural-density** version:

    Σ_j B_j/q_j < ∞,       Σ_j E_j/M_j < ∞.                      (4)

The activation-truncated batch count divided by X is at most B_j/q_j+E_j/X for M_j≤X, and zero otherwise. Indeed there are at most X/q_j eligible gate slots with k≥1. For each fixed j the latter error tends to zero, and it is dominated on its active range by E_j/M_j. Sum by dominated convergence and use the same bulk-tail argument. For example, when the absolute guards have already been fixed, delaying the first modulus in each batch until M_j≥2^j(1+E_j) guarantees the startup part of (4). It does not guarantee that all newly added guard rules have controlled own batches.

## 3. Why this changes the certificate, even for genuine congruence rows

Fix a nontrivial finite separator guard on k from the earlier-star construction, with established interval certificate (B,E). Fix one gate. Translate its earlier guard congruences k≡t mod d to n≡a+qt mod qd. Add any finite set of new owner moduli q p with distinct primes p and residues a mod q, larger than all guard moduli and at least an arbitrarily chosen M. Irrespective of the remaining residues of the owners, every first-owned hit in the batch lies in the same guard G. The induced row guards after the affine change of variable have the same mark budgets when p is coprime to every guard period. Thus the same conventional startup based on E can be charged on each row. By choosing sufficiently many large p, Σ 1/(qp) can be arbitrarily large; (1) instead uses only E/M for startup at every X, with no count of owners in the bound. This is strict against **adding those row certificates**; it is not a lower bound on all other ways of estimating these families.

The important typing is which coordinate owns the guard. Equal row widths, or equal unlabelled separator graphs after different affine changes, do not certify a common mask in absolute k. One must exhibit the common earlier bank, or another actual common guard. The remaining global task is to find a compatible infinite partition for which the guards' **own** rule layers satisfy the bulk condition in (3) or (4). The finite strict example does not solve that task. Conceptually, this is the same retained-coordinate rule as in the tetrahedron mixture problem: a shared observable has to live in one marked chart before it can be counted only once.

## Exact replay

The integer-scaled reciprocal calculation below tests 252 periodic masks, 514,080 weighted gate/cutoff inequalities, and 600 sharp finite-envelope cases.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let D=1n;for(let n=1n;n<=125n;n++)D=D/gcd(D,n)*n;
const h=n=>D/BigInt(n);
let masks=0, tests=0, sharp=0;
for(let p=2;p<=7;p++)for(let m=0;m<1<<p;m++){
 const bit=k=>m>>(k%p)&1; let b=0; for(let k=0;k<p;k++)b+=bit(k);
 let gap=0;
 for(let s=0;s<p;s++)for(let l=1;l<p;l++){let z=0;for(let i=0;i<l;i++)z+=bit(s+i);gap=Math.max(gap,p*z-b*l);}
 const E=Math.ceil(gap/p);
 for(let q=1;q<=4;q++)for(let a=0;a<q;a++)for(let K=1;K<=12;K++){
   let W=0n,T=0n,H=0n;for(let k=K;k<K+E;k++)H+=h(a+q*k);
   for(let k=K;k<K+17;k++){
    let w=h(a+q*k);W+=w;T+=w*BigInt(bit(k));
    if(BigInt(p)*T>BigInt(b)*W+BigInt(p)*H)throw Error("weighted envelope");tests++;
   }
 }
 masks++;
}
for(let q=1;q<=4;q++)for(let a=0;a<q;a++)for(let K=1;K<=12;K++)for(let E=1;E<=5;E++){
 let T=0n;for(let k=K;k<=K+E+2;k++)if(k<K+E)T+=h(a+q*k);
 let H=0n;for(let k=K;k<K+E;k++)H+=h(a+q*k);
 if(T!==H)throw Error("sharp");sharp++;
}
console.log({masks,tests,sharp});
```
