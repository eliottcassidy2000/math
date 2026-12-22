# Complete rectangular four-mark square rigidity, with a twelve-phase seam

2026-12-22. Combine the [gcd carry freeze](https://github.com/eliottcassidy2000/math/commit/b5f80d3e7bef259ce0876272adcace4da911f2b3) with [Hardy's invariant-center energy](https://github.com/eliottcassidy2000/math/commit/dd35d597acf56dfd16656a132c5df02e3d0d05b4). The additional work below classifies the full mixed high-to-low lane, including a previously hidden period-12 family.

## Theorem

Let 0<a<b, g=gcd(a,b), A=a/g, B=b/g, and M=(1+10^a)(1+10^b). If both x and M^2 x eventually use only 6 and 7 then x is rational; its eventual period divides 60g.

Define
- E5 = 1 if {0,A,B,A+B} has four distinct residues mod 5, otherwise 0.
- E3 = 1 if neither A nor B is divisible by 3, otherwise 0.
- E12 = 1 if, in either order, A mod 12 lies in {1,11} and B mod 12 lies in {5,7}, otherwise 0.

The exact count of purely periodic named binary tails is tr(C^g), where
C = [[1,1],[3 E3 + 12 E12, 10 E5]].
In particular primitive supports have exactly eleven tails if E5=1 and otherwise just the all-6 tail. At any dilation g the off-diagonal carry transition may add a new twelve-clock not visible at g=1.

The exact period-dividing-d count is tr(C_d^k), k=gcd(g,d), t=d/k, where
C_d=[[1,1],[3 E3 * 1_(3|t)+12 E12 * 1_(12|t), 10 E5 * 1_(5|t)]].
Ordinary Möbius inversion counts least period d. This formula distinguishes the 12-cycle from the original 3-cycle in the high-to-low lane.

## 1. Lane rigidity

By the preceding gcd carry theorem the actual carry is g-periodic, and the binary tape on each lane satisfies P(S)^2 u=K+v for P=(1+S^A)(1+S^B), with K=10c-d for consecutive carry phases c,d. Low lanes force the zero tape. High lanes have K=9 or 10. The invariant-center energy applies in both cases, since m=P(1)=4 and p=K/15 is 3/5 or 2/3; the fractional part of 4p is 1-p or p.

For clarity the relevant specialization does not require a general asymmetric stencil. Put H=P*P, so P^2=S^(A+B)H and Hu=K+v' for a binary shift v'. On a long segment of length N write W=sum u-pN, D1=sum(Pu-2)(Pu-3), D2=sum(1-u)v', D3=||(H-I)(u-p)||². All defects are nonnegative; fixed-range boundary differences are O(1). Expanding the integer quadratic charges gives
D1+D2=(K-4)W+O(1),
2D1+D3=L W+O(1),
where L=-5 for K=9 and L=-3 for K=10. (The second identity is the normal-operator energy identity ||P²w||²-||w||²=2(||Pw||²-||w||²)+||(H-I)w||², centered at p.) The coefficients on W have opposite signs; hence W and D3 are bounded. Individual integral defects in D3 eventually vanish. Thus
(H-I)u=K
exactly. Fixed extreme Laurent coefficients make this a deterministic finite-state binary recurrence, hence eventual periodicity. Its period average is p because H(1)-1=15.

## 2. Exact rectangular unit frequencies

For primitive A,B, any nonconstant Fourier frequency z of order n has H(z)=1, i.e. |P(z)|=1. All conjugates of the algebraic integer P(z) have modulus one, so by Kronecker it is a root of unity. Thus the five roots 1,z^A,z^B,z^(A+B),-P(z) sum to zero. The elementary weight-five case of the [classification of vanishing sums of roots of unity](https://arxiv.org/abs/2008.11268) (Christie–Dykema–Klep, Theorem 3.3) is either a regular pentagon or an opposite pair plus an equilateral triple.

- Pentagon: every input exponent difference is a multiple of n/5. Since gcd(A,B)=1, n=5. Exactly E5 controls this case.
- Opposite pair contains the fifth term: the remaining three corners form a triple, giving n/3|A,B because any three corners contain both edge differences. Hence n=3.
- Opposite pair uses two input corners: remaining two input corners must differ by a third-turn. A pair on an edge cannot work, since the complementary edge has the same difference (up to sign) and cannot be both a half-turn and third-turn. If the pair is a diagonal, n=6q and q divides both A+B and A-B, so q<=2. Thus n=6 or 12. At n=6 the factor modulus |1+z^A| is 2, sqrt(3), 1 or 0, and product one requires both A,B even, impossible. At n=12 direct elementary cosine values show product one requires one exponent congruent ±1 and the other ±5, except the possibility both ±4 excluded by coprimality. This is exactly E12. Finally n=3 gives |P(z)|=1 exactly when E3=1.

So the entire unit spectrum is among exact orders 3,5,12, with the stated congruences and no others. The constant mode is fixed by p. Conversely any binary periodic tape with mean p and these nonconstant frequencies satisfies Hu=K+u and P²u=K+S^(A+B)u.

## 3. Binary CRT classification and twelve-phase count

Split the modes into period-five and period-twelve components. Their CRT coordinates are independent; a binary-valued sum cannot have two nonconstant independent components (both nonconstant differences would be nonzero integers and the range would span at least two). For K=9 the mean3/5 forces the period-five component, giving the ten weight-three words if E5=1. For K=10 the mean2/3 forces the period-twelve component.

Without primitive twelfth frequencies the only possibility is period3 of weight2, giving exactly three words when E3=1. With E12=1, E3=1 as well. Write a 12-periodic word as a 3-by-4 CRT board. Frequencies 3 and primitive 12 have these two exact consequences:
- every column has sum two, since there is no nonconstant frequency independent of the mod-3 coordinate;
- within each row, opposite column pairs have equal sum, since the primitive-12 contribution changes sign after translation by two in the mod-4 coordinate.

Therefore each row is constant zero (weight0), constant one (weight4), or has two complementary opposite pairs (weight2, four choices). Total weight8 leaves two possibilities. Two constant-one rows and one zero row give the three period-three words. One constant-one row and two mutually complementary weight-two rows give 3*4=12 additional words. All have the required Fourier support and least period12. Their twelve named phases form one cyclic orbit. This explains the extra 12 in the theorem: the high-to-low transition can retain a mixed 3-by-4 antipodal CRT mode, even while the homogeneous carry can only see the pentagon.

For general g interleave independent lane choices along the cyclic carry word, yielding the stated trace. For period d the actual carry has period k=gcd(g,d); the remaining lane period t=d/k is coprime to g/k. The normalized shift multiplication by g/k permutes each lane's period-t positions and preserves the spectral counts. This proves the refined trace and period bound.

## 4. Examples and checks

- A=1,B=2: E5=E3=1,E12=0, C=[[1,1],[3,10]], recovering the four-consecutive-ones family.
- A=1,B=5: E5=0,E3=E12=1, C=[[1,1],[15,0]]. At g=2 count 31; all 12 new mixed-lane words occur because 1->0 carries can be followed by a zero lane.
- A=1,B=7: E5=E3=E12=1, C=[[1,1],[15,10]]. At g=2 count 131, including period24 from a high-to-low mixed lane.
- The actual 12-bit word 101111110100 gives the 10/11 weighted band for A=1,B=5; its rotations and the three period-three words exhaust that band.

An exact finite window test over all 4096 twelve-bit words for A,B in {1,5,7,11} yielded precisely 15 or 3 in the cases specified by E12. This direct verification is not the proof; the CRT board classification gives it at unrestricted A,B.

Archive splices: [3x4 binary board reconstructions from two named comparisons](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) motivates the CRT cuboid read; [pentagon graph and hexagon coherence](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57) supplies the prime-five phase; [heptagon negative-root/antipode clock](https://github.com/eliottcassidy2000/math/commit/88c8274e76c36ef6ec7b1211f8b472f9f0dee7b6) points to the mixed-mode sign reversal. Together with the local checkerboard of the prior proof, the result closes the full rectangle family, not arbitrary irregular four-mark supports or pi itself.
