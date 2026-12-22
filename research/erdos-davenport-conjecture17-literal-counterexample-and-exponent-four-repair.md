# Published Conjecture 17 also fails as stated; sharp repaired theorem for exponent four

2026-12-22. The original [Chang–Chen–Qu–Wang–Zhang, On the Number of Subsequences with a Given Sum in a Finite Abelian Group, EJC 18 (2011), P133](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/) has two concluding conjectures on p.8. Hardy's team separately refuted Conjecture 16. Here is a short **independent disproof of Conjecture 17 as literally printed**, with unbounded length in a fixed order-eight group, and a proof of a natural translation-invariant replacement for all finite abelian groups of exponent dividing four. We do not claim priority over any corrections in the later literature.

## 1. The literal conjecture and counterexample

The paper defines E(S) on p.4 to be the set of g with indexed subsequence count N_g(S)=2^(|S|-D(G)+1). Conjecture 17 assumes that S has no zero terms, E(S) is nonempty and contains no nontrivial subgroup, and D(G)=1+sum(n_i-1) for invariant factors n_i. Its conclusion is |S|<=sum n_i.

Take G=C2 direct sum C4, basis e=(1,0), f=(0,1). Choose, for arbitrary r>=4,
```
S = e repeated r times, f,f,-f.
```
D(G)=1+(2-1)+(4-1)=5 by the elementary 2-group Davenport formula. Thus |S|=r+3 and the prescribed equality count is 2^(r-1). In C2, r copies of e give exactly 2^(r-1) subsets of each parity. In C4 the three indexed terms f,f,-f have counts
```
target   0 1 2 3
count    3 3 1 1
```
The literal product decomposition gives, at either first coordinate, N_g(S)=2^(r-1)*(3,3,1,1), in the second coordinate order0,1,2,3. Consequently
```
E(S) = C2 x {2f,3f}.
```
This is nonempty and does not contain the identity (0,0), hence contains NO subgroup at all, in particular no nontrivial subgroup. All terms of S are nonzero. But r+3>6=sum n_i for every r>=4, with arbitrarily large violation in this FIXED group. For example r=4 yields length7 and count array [[24,24,8,8],[24,24,8,8]], prescribed minimum8.

The issue is that containing a subgroup is not invariant under translation of E(S). This is distinct from the genuinely intersecting-atom counterexample to Conjecture16. The paper might have intended 0∈E(S), or that E(S) contain no translate of a nontrivial subgroup. These stronger hypotheses are not the printed one. The displayed example does not refute those repairs: E(S) contains full cosets of C2 and 0∉E(S).

For an infinite fixed-rank family, replace C4 by C_N with N=2^a>=4, and f,f,-f by (N-2) copies f and one -f. The target (N-2)f has exactly one representation, while 0 has N-1 representations; thus E(S) is nonempty and omits 0. The same C2 repeat product violates length bound N+2 for r>=4.

## 2. The repaired theorem for G=C4^a direct sum C2^b

Suppose S has no zero terms, contains a minimal-count target g, and E(S) contains no coset of a nontrivial subgroup. Then
```
|S| <= 4a+2b.
```
This is the original bound, with the translation-invariant hypothesis. The proof only needs exclusion of cosets of order-two subgroups. The same result holds with the alternative condition that 0 is a minimal-count target and E(S) contains no nontrivial subgroup. For homogeneous C4^a no subgroup hypothesis at all is needed: the proof below shows any nonzero-term extremal sequence has length <=4a, even for a nonzero target.

Proof. Flip the signs of the terms in one indexed subsequence summing to g. Toggling their inclusion bits shifts every target by -g, so the new sequence T satisfies N_0(T)=2^(|T|-D(G)+1) and E(T)=E(S)-g. No zero terms are introduced. Under the coset-exclusion assumption T has NO term of order two: toggling one such term h leaves all counts invariant under translation by h, so E(T) would contain {0,h}. Under the alternative 0∈E(S) take T=S outright, giving the same.

Let D=3a+b+1. We can remove exactly t=|T|-D+1 terms, leaving a sequence P of length D-1 with a unique zero sum. If t<0 the desired bound is trivial. To construct P, at each step choose a term x from a nonempty zero subsequence. The shorter sequence has positive counts at both 0 and -x. The paper's Theorem2 bounds them below by half the former minimum; their sum is the old minimum, so equality holds separately. Repeat. (For this group one can alternatively use the binary minimum-weight support subspace and delete an information set.)

Let A be the t deleted terms, and U={u:N_u(P)=1}. Every group element occurs as a subset sum of P: otherwise appending its negative would create a zero-free sequence of length D, impossible. Since
```
2^t = N_0(T) = sum_{indexed J subset A} N_(-sum J)(P),
```
all the 2^t summands equal one. Thus every subset sum of the sequence -A lies in U, including zero.

**Key quotient injection.** U projects injectively to G/2G, an elementary binary space of dimension a+b. If two distinct elements x,y of U had the same image, h=x-y would be a nonzero order-two element of 2G. Its quotient is C4^(a-1) times C2^(b+1), with Davenport constant D-2. In that quotient the target of x has N_x(P)+N_y(P)=2 representations, whereas Theorem2 gives at least 2^((D-1)-(D-2)+1)=4. Contradiction. This argument also follows directly by the binary polynomial footprint bound on the quotient (degree <=3(a-1)+(b+1)=D-3).

Now if the t images of the terms of -A in G/2G were linearly dependent over F2, a nonempty subset B would sum to zero in that quotient. Both its actual sum and 0 belong to U, so the injection forces actual sum zero. Choose any term u in B. The singleton u and complementary subset sum -u both belong to U and project to the same quotient element (the quotient has exponent two). Injection implies u=-u, i.e. u has order two (not zero). This contradicts the absence of order-two terms. Thus the images are independent, t<=a+b, and |T|=D-1+t<=4a+2b.

For homogeneous C4^a, the same proof needs no order-two-term exclusion assumption on all T: each deleted single term lies in U by the equality sum, and if an order-two term lies in U then it projects to 0, already represented by 0∈U. Injection excludes it automatically. Thus the length bound still holds under the original weaker hypothesis, and independently of the intersecting minimal-support obstruction in Conjecture16.

No relation between the ranks a,b is required. At a=0 the corrected no-coset assumption is impossible for nonempty nonzero-term S, as the group has exponent two, so the assertion holds trivially. The mixed C2,C4 sharpness under the corrected hypothesis is a separate question; the length upper bound is not claimed attained for b>0.

## 3. Finite replay of the counterexample

```js
for(let r of [4,5,8]){
 let C=[...Array(r).fill([1,0]),[0,1],[0,1],[0,3]],N=[Array(4).fill(0),Array(4).fill(0)];
 for(let m=0;m<2**C.length;m++){let x=0,y=0;for(let i=0;i<C.length;i++)if(m>>i&1){x+=C[i][0];y+=C[i][1]}N[x%2][y%4]++}
 if(N.some(row=>row.some((v,j)=>v!==2**(r-1)*(j<2?3:1))))throw Error("counts");
 console.log(r,N);
}
```

This is a disproof of the published literal Conjecture 17 (in addition to the team Conjecture16 result), and a partial theorem for its natural repair. Neither is presented as a numbered Erdős conjecture or an established priority claim.

## Archival inputs

- [July translation-quotient root displacement](https://github.com/eliottcassidy2000/math/commit/29eb19a0d7d6992ffa404cf296936de01bdc8314): a marked zero-displacement orbit is not the same as a fixed locus. Here the equality set is translated by sign flips; the literal subgroup hypothesis is not preserved.
- [March sheaf/reversal sign ledger](https://github.com/eliottcassidy2000/math/commit/19443d9b5f048c38fd18d59f194a0269928c3a89): exact sign choices matter before quotienting. In this proof partial sign reversal literally toggles the inclusion vector and shifts the sum target.
- [March hidden disjointness invariant](https://github.com/eliottcassidy2000/math/commit/272498152701419248cbd338258db39fef3de0e1): equal coarse cycle counts fail to distinguish disjoint structures; the repaired length bound avoids disjointness by injecting unique represented values into the actual quotient.
