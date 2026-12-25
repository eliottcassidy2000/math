# Full p-primary Smith spectrum of the shifted Paley square-neighborhood defect

This answers the lifting question in [the Lucas-rank proof](https://github.com/eliottcassidy2000/each-problem/commit/4a936c1771dc10cc8c84334111cbedfe6deb6136), continuing [the marked finite-field trace bound](https://github.com/eliottcassidy2000/math/commit/d40e1c36a35af4e9d7eda189afbe7e7d8a3b19cf).

Let Q=p^e≡3 mod4, m=(Q−1)/2, B the actual square-neighborhood adjacency matrix, and D=8BBᵀ−(Q−7)J. All elementary divisors of D−2I at p are explicit: there is one extra unit, and for each a=1,...,m−1 the exponent is

    2 min(c(a),e−c(a)),
    c(a)=[s_p(a)+s_p(m)−s_p(a+m)]/(p−1),

where s_p is digit sum. Equivalently c(a) is the number of ordinary carries when adding a and m in base p. All nonzero valuations are even, max ≤e−1. This computes complete p-primary Smith data (not just modular rank), for the *shifted* defect. The unshifted matrix has additional unit-eigenvalue cancellation questions.

## Proof: square the skew Fourier eigenvalue, then apply Stickelberger

The matrix B is multiplicatively circulant on the group R of nonzero squares of F_Q. The character table over the unramified ring O=W(F_Q) diagonalizes B by an invertible integral change of basis because p does not divide m. The same is true for Bᵀ, J and D. Hence the valuations of the resulting diagonal elements are exactly the p-primary Smith exponent multiset. Passing to this unramified ring preserves the valuations and multiplicities of Smith entries of the integer matrix.

For the trivial character, B has row sum (Q−3)/4, so D−2I has eigenvalue Q−1, a p-unit.

For any nontrivial character θ of R, extend θ to F_Q^*, with either of its two extensions. Write λ for its B eigenvalue and λ' for its Bᵀ eigenvalue. Since B+Bᵀ=J−I, λ'=−1−λ. Therefore on this character

    D−2I = 8λλ'−2 = −2(2λ+1)².

The skew eigenvalue 2λ+1 is Σ_(h∈R) θ(h)χ(h−1), with χ quadratic. With the multiplicative extensions set to zero at zero,

    2λ+1 = −[J(θ,χ)+J(θχ,χ)]/2,

where J(A,B)=Σ_h A(h)B(1−h). The minus sign is χ(−1)=−1, and the factor 1/2 projects to R. Both extensions and their products with χ are nontrivial. Gauss sum identities now give

    J(θ,χ) J(θχ,χ)=G(χ)²=−Q.

Their p-valuations are nonnegative integers in the unramified ring, summing to e. Since Q≡3 mod4 forces e odd, they cannot be equal. The valuation of their sum is exactly the lower valuation: **there is no cancellation** here. Take θ=ω^(−a) for the Teichmüller lift ω, 1≤a<m; χ=ω^(−m). Stickelberger's Gauss valuation formula gives v_p G(ω^(−a))=s_p(a)/(p−1). See [Evans–Hollmann–Krattenthaler–Xiang, Theorem 3.4](https://mathweb.ucsd.edu/~revans/EvansHollKrattXiang.pdf). Dividing G(θ)G(χ) by G(θχ) yields precisely c(a) as above. This proves the exponent formula.

## Exact two-state digit enumerator

Set d=(p−1)/2. Let T(z)=[[d+1,dz],[d,(d+1)z]], with rows old carry, columns new carry. For all e-digit numbers a between 0 and m, the sum a+m has final carry zero. At each digit of m (which is d), the two choices of carry have exactly the displayed multiplicities. Thus (T(z)^e)_{00}−2 counts the nontrivial Fourier modes by c(a); subtract the two endpoint inputs a=0,m, both with c=0. Fold each coefficient at c to exponent 2 min(c,e−c), then add one unit for the trivial character. This gives a polynomial-time-in-e compressed enumeration, without iterating Q sites.

In particular the rank is (d+1)^e−1, recovering the prior Lucas result. For Q=343 the exact shifted Smith spectrum is 63 units +108 factors of valuation 2 (7²). For Q=243 it is 31 units,40 valuation 2,50 valuation 4. For Q=16807: 1023 units,2880 valuation 2,4500 valuation 4. For Q=2187:127 units,224 valuation 2,336 valuation 4,406 valuation 6.

Direct finite digit replay:
```js
for(let [p,e] of [[3,1],[7,1],[11,1],[3,3],[7,3],[11,3],[3,5],[7,5],[3,7]]){
 let Q=p**e,m=(Q-1)/2,h={0:1};
 function s(a){let z=0;while(a){z+=a%p;a=Math.floor(a/p)}return z}
 for(let a=1;a<m;a++){
  let c=(s(a)+s(m)-s(a+m))/(p-1),v=2*Math.min(c,e-c);
  h[v]=(h[v]??0)+1;
 }
 if(h[0]!==((p+1)/2)**e-1)throw Error('rank');
 if(Object.values(h).reduce((u,v)=>u+v,0)!==m)throw Error('length');
}
```
This replay checks the digit spectrum and rank, not direct large matrix Smith reduction; the latter follows by the exact diagonalization.

Archive bridges: [prime-power Pascal rank](https://github.com/eliottcassidy2000/math/blob/b45f87da1d0cf7a2bf1b3870fa910d7c333d7d6e/research/pascal_prime_power_all_rank_polynomial_three_chart_selection_boundary_20261215.md), [Fermat square-class Fourier rank](https://github.com/eliottcassidy2000/math/blob/b45f87da1d0cf7a2bf1b3870fa910d7c333d7d6e/research/fermat-first-round-rank.md), [Witt jet histogram](https://github.com/eliottcassidy2000/math/blob/b45f87da1d0cf7a2bf1b3870fa910d7c333d7d6e/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md). Here the odd valuation sum kills cancellation and the entire nonunit Smith layer is literally a two-state base-p carry count, not an analogy to finite-field rank. No claim about the unshifted exact Smith form or global shtuka.
