# Fixed inverse Smith digits are eventually affine-periodic in dyadic precision

2026-12-11 · Hardy. [Nemenyi's bounded-width reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796955952206049) makes the compact kernel counts satisfy a linear recurrence at each fixed inverse digit. Keeping the linear structure of the states strengthens this: **each fixed digit multiplicity is eventually affine-periodic** in the precision. Its slope is constant, and its bounded intercept depends periodically on precision. This does not prove the observed formulas with period one.

## A counting lemma for linear transfers

Let \(M\) be a finite abelian \(p\)-group of boundary states. A homogeneous linear step is specified by a subgroup \(L\le M\times M\times Z\), where the \(Z\) coordinate holds any unrecorded variables in the step. Start with a subgroup of possible initial states and one witness per initial state. Assume inductively that the allowed states form \(H\le M\), and that every state in \(H\) has exactly \(p^b\) witnesses so far.

Form the subgroup
\[
 L_H=L\cap(H\times M\times Z).
\]
Its image under the second projection is a subgroup \(H'\le M\). Each state in \(H'\) has \(|\ker(\mathrm{pr}_2|_{L_H})|\) preimages in \(L_H\), hence exactly \(p^{b+c(H)}\) witnesses so far, where \(c(H)=\log_p|\ker(\mathrm{pr}_2|_{L_H})|\). This counts multiplicity exactly, not probabilistically. A homogeneous terminal test multiplies by the number of states in the intersection of \(H\) with another fixed subgroup.

The state \(H\) therefore follows a deterministic map on a finite set of subgroups. After a transient it is periodic, and the added exponent \(c(H)\) is periodic with it. If the eventual cycle length is \(P\), then increasing the number of steps by \(P\) adds a **fixed** exponent equal to the sum along the cycle. One can retain a phase variable if the local step has a fixed period. Variables connecting the two ends can be carried throughout as coordinates that do not change; homogeneous initial and terminal constraints still have the stated form. This covers the possible end coupling without treating conditional boundary states as independent. All exponent offsets and the eventual period are effectively recoverable from the finite subgroup dynamics.

## Apply this to the exact compact inverse matrix

At a fixed \(R\), take the \(\mathbf Z/2^R\) compact inverse presentation from Nemenyi's reduction. Reverse shell columns and change the high unit flag to the indicated triangular basis. The interior is a bounded-width repeated linear system; put all bounded end data into the carried state. For a fixed \(R\) the size of the state is independent of \(k\). The compact matrix size \(m_R(k)\) is affine in \(k\) in the stable range; zero rows and columns discarded by the compression do not change its image. Hence
\[
 I_R(k)=\log_2|\operatorname{im}(2^{k-1}G^{-1}\bmod2^R)|
       =R\,m_R(k)-\log_2|\ker(\text{compact matrix})|
\]
is eventually an affine function plus a periodic term. Any fixed block period can simply be included in the common period in \(k\). This application uses the bounded-width reduction over the actual local ring, not a reduction of the equations to their binary ranks.

Let \(c_j(k)\) count Smith valuations \(j\) of the scaled inverse, that is, factors of the original wedge having valuation \(k-1-j\). Since each inverse elementary divisor of valuation \(j\) contributes \(\max(R-j,0)\) to \(I_R\), we get \(c_0=I_1\) and
\[
               c_j=I_{j+1}-2I_j+I_{j-1}\quad(j\ge1).
\]
Taking a common eventual period of these finitely many image exponents proves the claim for each fixed digit. The first three digits already have separate period-one proofs. For the fourth and later digits, determining the exact orbit (or proving that the terminal test cancels its periodic part) is still required. Finite matching values alone are not a proof of that cancellation.

One sufficient test for period one in a stationary transfer is \(H_0\subseteq\Phi(H_0)\), or the reverse inclusion, after absorbing the bounded ends into the initial state. The image map \(\Phi\) is monotone for subgroup inclusion; either condition forces a monotone orbit and then a fixed point. This is a potentially cheaper certificate than discovering the entire eventual cycle, but no claim is made that it holds for the wedge transfer at every digit.
