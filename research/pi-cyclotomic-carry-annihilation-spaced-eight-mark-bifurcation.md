# Cyclotomic carry cancellation and the spaced eight-mark bifurcation

22 December 2026. Exact arithmetic theorem and explicit irrational constructions. This extends the carryful four-mark and five-mark calculations of the seminar, and the signed energy theorem (44bc59aad31deac0f18197aeb0225a148aec1275).

## 1. Carry annihilation without any energy or carry-height assumption

Let S advance a decimal digit tape by one. Let P be an integral polynomial, M=P(10) a positive integer, and let d,e be the genuine decimal digits of x,Mx, respectively. There is a bounded integer carry sequence C satisfying

    P(S)d + SC - 10C = e.

This follows by subtracting the fractional suffix expansions after multiplying and noting that the difference is an integer; the suffixes are bounded, hence so is C. Choose the usual expansions, not terminal nines.

Let Q be an integral polynomial with Q(1)=0, and define B=(||QP||_1+||Q||_1)/2. If d and e eventually have only 6 and 7 and B<9, then Q(S)C eventually vanishes. In fact, QP and Q both have coefficient sum zero, so their actions on these digits are their actions on binary tapes, and |QP d-Qe|<=B. Writing D=QC, the exact recurrence is 10D-SD=QP d-Qe. For every sufficiently large i,

    D_i = sum_{j>=0}10^(-j-1)(QP d-Qe)_(i+j).

Boundedness removes the remainder, |D_i|<=B/9<1, and integrality forces zero. This is independent of the size of M or carry. It does not require P(1)=1 or any congruence of P(1).

In particular take P to be a product of k<=3 geometric stencils (possibly different spacings and lengths),

    P=prod_(j=1)^k (1+S^h_j+...+S^((m_j-1)h_j)),
    Q=prod_(j=1)^k (1-S^h_j).

Both Q and QP have l1 norm <=2^k, since QP=prod(1-S^(m_j h_j)). Thus B<=2^k<=8. If L=lcm(h_1,...,h_k), Q divides (1-S^L)^k. Consequently the k-th L-step difference of C vanishes eventually. Along each L-lane a bounded sequence with zero k-th difference is constant (it is a polynomial of degree <=k-1). The genuine carry is eventually L-periodic. In particular every square or cube of an arbitrarily long spaced repunit has constant carry along each spacing lane, if the two tapes are pure.

## 2. Local noise budget

Without any purity assumption, each digit belongs to [0,9], so |QP d-Qe|<=9B. Suppose at times i,...,i+t-1 every input/output position actually addressed by QP/Q has a good digit. Then

    |D_i| <= (B/9)(1+8*10^(-t)).

For k=2, t=1 suffices (bound 0.8); for k=3, t=2 suffices (bound 0.96). Hence a nonzero mixed carry difference certifies a bad digit on one of at most 4+4 positions for squares, or 16+16 positions for cubes. On any interval the number of nonzero D entries is at most 4 times the combined bad-digit counts for k=2, or 16 times for k=3, in the expanded interval of accessed positions. Repeated shifts can only lower the constants. This is an exact transfer of defect support, not digit randomness or a proof about pi.

## 3. Eight marks: spacing reopens irrationality

Let M_h=1+10^h+...+10^(7h). The unspaced square M_1^2 has exactly the period-dividing-seven binary tapes, as proved in 193612922972cb41cec2f713c07de842b602bd8a. Surprisingly, every h>=2 admits uncountably many irrational x for which x and M_h^2 x both eventually use only 6/7.

For the binary tape u subtract the constant 2/3; M_h^2=1 mod 3, so this changes the carry only by a constant. Write w=P(S)u, where P is the square stencil with weights 1,2,3,4,5,6,7,8,7,6,5,4,3,2,1 at step h. The allowed output is v_i=w_i+c_(i+1)-10c_i in {0,1}. Choose the cyclic h-lane carry pattern (1,3,3,...,3). Section 1 shows the lane constancy is necessary, but the construction below shows this particular carry pattern is feasible.

Lane 0 (1->3) requires w in {7,8}. The register 00000010000000 has two first-bit-distinct return words 010000000 and 10000000. Their nine and eight weighted windows are respectively (7,7,7,7,7,7,7,7,8) and eight copies of 8. Both restore the register. Arbitrary concatenations are valid and uniquely decodable, giving uncountably many tapes on this lane.

Final lane (3->1) needs w in {29,30}. Register 11010010101010 has the return word 10010110010011010010101010 of length 26. All its weighted windows belong to {29,30}, and its final 14 bits restore the register.

All intervening lanes (3->3) need w in {27,28}. Repeat 1110000, a seven-period word of weight three; the square stencil has output 27+u shifted (as can also be checked directly).

Interleave the lanes. The prescribed carries satisfy the exact digit recurrence. The geometric suffix sum of the carry terms telescopes to an integer, so the output tape genuinely represents the fractional part of M_h^2 x, no formal carry artifact. Uncountably many choices of the prefix-free loop stream give uncountably many x; only countably many are rational. In particular the exact period-seven rigidity at unspaced eight marks does not extend to *any* nontrivial spacing.

Replay of the only finite windows used:

```js
function check(s,r,A){
  let W=[1,2,3,4,5,6,7,8,7,6,5,4,3,2,1], initial=s;
  for(let b of r){
    let t=s+b,w=[...t].reduce((a,v,i)=>a+Number(v)*W[i],0);
    if(w!==A&&w!==A+1)throw Error("bad window");
    s=t.slice(1);
  }
  if(s!==initial)throw Error("bad return");
}
check("00000010000000","010000000",7);
check("00000010000000","10000000",7);
check("11010010101010","10010110010011010010101010",29);
check("11100001110000","1110000",27);
```

## Structural archive

* [March simplex-cuboid binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): geometric sums expanded into exactly three signed difference legs, rather than a long board.
* [March skip-hierarchy tournament wavelet](https://github.com/eliottcassidy2000/math/commit/c8eb4fdedcb93257970a620d7a674ca77c0ef93a): keep spatial distances as separate probes; the carry defect is a high mixed skip coefficient, not a raw digit.
* [June 7-piece inclusion-exclusion tournament tiling](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1): third finite difference annihilates the cell-affine staircase but not Hamiltonian multiplicity. Here exactly the same alternating cube annihilates carry curvature, but does not annihilate the independent binary lane language. That separation is why five marks and spaced eight marks can branch despite completely controlled carries.

The remaining target is a pi-specific constraint. The theorem rules out the argument that bounded or periodic carry alone must imply digit periodicity. It provides exact sparse fault witnesses for an arithmetic model, which may be used separately from the signed positive-energy test.
