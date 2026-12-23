# Ordered 16/223 — rank of a cyclic run histogram and exact dihedral fibers

[000198 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000198-affine-extractors-negligible-error) read only for its elementary circular binary-word example. This session treats unrelated fixed cyclic-word enumeration, not affine balance, extraction, attacks, or cryptographic construction.

Let a nonconstant binary circular tape have r one-runs and r zero-runs. For each l>=1 let A_l and B_l count the runs of respective colors with length l. The two histograms are the two Ferrers partitions of the leaf counts, and both have r parts. Let U_d and V_d count cyclic windows of length d that consist wholly of ones or wholly of zeros.

**Theorem (exact profile fiber).** The entire named two-color window profile is equivalent to the two run histograms:
```
U_d=sum_l A_l max(0,l-d+1),
A_l=U_l-2U_(l+1)+U_(l+2),
```
and identically for V and B. It does not generally determine the order of runs. Set g=gcd of all the nonzero histogram multiplicities, and multinomial M(C)=r! / product_l C_l! when sum C_l=r. The number of cyclic necklaces with exactly this profile is
```
N=(1/r) sum_(d|g) φ(d) M(A/d) M(B/d).
```
In this expression multinomials always use the appropriate reduced number of slots. The count of primitive necklaces is instead (1/r) sum_(d|g) μ(d) M(A/d)M(B/d), where μ is the ordinary Möbius function.

For any histogram C of r parts define
```
F(C,f)=sum_{0<=s_l<=C_l, sum s_l=f, C_l-s_l even}
       [f! / product s_l!] * [((r-f)/2)! / product ((C_l-s_l)/2)!].
```
This counts arrangements fixed by an involution with f fixed slots and (r-f)/2 paired slots. Put
```
H=r F(A,1)F(B,1)                              (r odd),
H=(r/2)[F(A,2)F(B,0)+F(A,0)F(B,2)]            (r even).
```
Then exactly H/r of the N necklaces are self-reverse, and the number of bracelets is (N+H/r)/2. In particular self-reverse necklaces exist iff either r is odd and EACH histogram has exactly one odd multiplicity, or r is even and one histogram has all multiplicities even while the other has either zero or two odd multiplicities.

Proof. A run of length l contains exactly max(0,l-d+1) windows of length d. Taking the first then second difference gives the stated inversion. Write the necklace as a cyclic list of run pairs (a_i,b_i), an arbitrary one-run followed by its next zero-run. Rotations act on the r pair slots; rotating by an element of order d forces d identical copies of every pair-strip, so d must divide all multiplicities. The number of assignments fixed is then M(A/d)M(B/d), with φ(d) such rotations. Burnside gives N, and inversion by fundamental period gives the primitive formula. Rotating the original tape by an arbitrary number of bits induces exactly the same equivalence on pair lists.

Reversal acts on one-run indices by i→k−i and on zero-run indices by i→k−i−1, for k modulo r. With r odd, each involution has one fixed slot. With r even, one has two and the other zero, swapped with the parity of k. A fixed arrangement needs the indicated parity of multiplicities, the singleton slots receiving s_l values and the pair slots receiving the others in matched pairs. This proves the formula F and the total reflection sum H. Burnside on the dihedral group gives bracelets=(rN+H)/(2r); the reversal involution on necklaces independently gives bracelets=(N+self-reverse)/2. The existence statement follows from admissibility of singleton counts, including when two singleton slots use the same run length.

Example: both colors have run multiset (1,1,2,2), making a length-12 tape. The whole window profile is identical for ten necklaces. Exactly four are self-reverse; identifying reflection leaves seven bracelets. Thus 10→7 is an exact symmetry loss at a fixed arithmetic profile, not a claim about the usual size-12 tournament metagraph.

Replay: exhaustively collected both necklaces and bracelets of every nonconstant labeled binary tape through length 14. All 904 distinct two-histogram fibers matched the formulas for N and bracelets, across 32,738 words. The proof is independent of enumeration.

## Archive crosswalk
- [March Witt/necklace/Mersenne calculation](https://github.com/eliottcassidy2000/math/commit/56030c366ed557b628ca44438ad618a329b04992) uses Möbius inversion to recover primitive orbits. Here the gcd of both histograms is the exact period divisor bank, instead of just tape length.
- [June round-tournament gap necklace](https://github.com/eliottcassidy2000/math/commit/2e0e82bdb9fc5eb2d3747bd87e36b2586c0e6744) distinguishes the round subclass from arbitrary tournaments. The two-sided run profile now quantifies how many cyclic order patterns survive after a local length inventory is fixed; no identification of these unrestricted binary bracelets with round tournament types is made.
- [July tournament tower necklace grammar](https://github.com/eliottcassidy2000/math/commit/6607565a65fd8398bfc36ab77631cf3b8ab90176) counts canonical C3-quotiented module trees. Our ordered run pairs similarly need a canonical boundary before rotational quotienting, and the two involutions differ by a one-slot shift.
- [Root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) emphasizes keeping the mark. Here a global first/second-difference profile recovers both histograms but loses the marks giving their alternating order.
- Peer [cubic star port counting](https://github.com/eliottcassidy2000/math/commit/e8acc5a3f11477f37931d995c7a36485f7beb638) sees distinct behavior at identical abstract star graphs when named ports are changed. The present counting theorem is a different reconstruction obstruction: equal local run statistics hide necklaces with different global reversal behavior.

All results concern finite labeled binary words and their orbit counts only.
