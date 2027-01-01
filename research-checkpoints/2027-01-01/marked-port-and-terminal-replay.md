# Marked resolvent ports and terminal replay certificates (2027-01-01)

## 1. Arithmetic tensor curve transfer: named tournament spectra

Source pass: [OpenAI Math history, Dec 31](https://github.com/openai/math/blob/main/history.md#december-31-2026) (history blob 46b5d8f947bb508dc80f8b37d37bae998912667f), the [reading table](https://github.com/openai/math/blob/main/preprints/The-arithmetic-tensor-curve-December-30-2026/guide/README.md) and [IV, introduction](https://github.com/openai/math/blob/main/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L114-L350). The paper proposes spectral recovery via cyclic intersection traces. The result here is an independently proved finite-dimensional marked extension, not verification of the geometric construction, GRH or automorphic occurrence.

Let A be a named n-by-n skew tournament sign matrix (diagonal zero, off-diagonal ±1). Write D(z)=det(zI-A) and R=(zI-A)^(-1). One signed apex b has skew matrix [[A,b],[-b^T,0]] and characteristic polynomial D_b=D(z)(z+b^T R b). Since R=(zI+A)(z²I-A²)^(-1) and the skew term drops, D_b=D(z)[z+z b^T(z²I-A²)^(-1)b]. Thus all named one-apex spectra factor through A² (which also determines D for a real skew matrix). Conversely averaging D_b over all sign vectors gives zD+D' by the determinant derivative formula. The map D->zD+D' is injective on polynomials by leading degree. Extract b^T A² b from the third inverse-power coefficient of D_b/D; every off-diagonal entry of A² is recovered by Walsh polarization, and the diagonal is -(n-1). This is exact blindness to orientation, not just forgotten labels.

Two apices b,c coupled by sign epsilon have skew block [[A,b,c],[-b^T,0,epsilon],[-c^T,-epsilon,0]]. The Schur complement of zI-A gives determinant D times
(z+b^TRb)(z+c^TRc)-(-epsilon+b^TRc)(epsilon+c^TRb).
Subtracting opposite signs gives
D_{b,c,+}-D_{b,c,-}=-4D b^T A(z²I-A²)^(-1)c.
The coefficient of z^(n-2) is -4 b^T A c. For regular A, b=1-2e_i,c=1-2e_j gives -16 A_ij, so two spectra per named pair recover the literal board, with either parity handled in general by the mixed four-probe difference from baseline sign vector 1. Modulo 2 the tournament sign matrix is J-I; even n gives an odd determinant, odd n gives rank n-1 since an even principal minor has odd determinant. For regular odd A the kernel is exactly the constant direction.

**Logarithmic pair bank under the simple-frequency promise.** Suppose all nonzero eigenspaces E_j of A² are two-dimensional, with eigenvalue -lambda_j². Choose a reference rotation J_j on E_j extended by zero elsewhere. The restriction A|E_j equals ±lambda_j J_j. Distinct poles in z² of the rational two-port difference distinguish the signs whenever b^T J_j c !=0. For any nonzero matrix M, independent uniform sign vectors satisfy Pr(b^T M c !=0)>=1/4: reveal all but one c bit in a nonzero row to see Pr(Mc!=0)>=1/2, and condition on c and expose all but one b bit for the second half. Thus a greedy choice resolves at least a quarter of remaining planes and at most 1+floor(log_(4/3) r) pairs suffice for r>0 frequency planes. This is a deterministic existence/selection certificate once A² is known, not an efficient runtime claim. Repeated frequencies (particularly Paley) remain the nontrivial case.

The fourth-coefficient identity was independently checked by summing squared 4-by-4 principal Pfaffians on every labeled n=2,3,4 board and every b,c: 16,928 exact tests.

## 2. Principia source transfer: finite marked terminal compiler

Source: [Principia public dataset](https://huggingface.co/datasets/principia-math/collatz-campaign) revision 3cb98a97e88251b7b290135ff993662ae8d0a11d, checked unchanged Jan 1; exported verified rows 580-584 read, including actual Lean declarations/proofs. This extends rows 580-581 (InverseReplayOne). The proof here is elementary, not an independent Lean kernel replay.

Shortcut T(x)=x/2 on even x, (3x+1)/2 on odd x. Fix a positive integer r, t>=0 and a parity word of h shortcuts with q odds terminating at y=r+3^q t from x>0. Replay its inverse sequence from r. Each step remains integral: subtract 3^q t at endpoint, and every reverse even step doubles this difference while every odd reverse step doubles and divides by 3. Odd reverse step (2z-1)/3 is positive when z>0 and integral, and is odd; the reversed even step is even. Induction gives a positive u ending at r with exactly that word, and x=u+2^h t.

If x<y then u<r: otherwise the affine formula 2^h r=3^q u+C with C>=0 gives 2^h>=3^q, which precludes x<y. Conversely each actual word from u<r to r lifts with the same parity for all integer t>=0 (the starting difference is divisible by 2^h). It gives a smaller ancestor exactly when (2^h-3^q)t<r-u. Thus if 3^q>2^h all lifts qualify; if 3^q<2^h the finite initial fringe has max t=floor((r-u-1)/(2^h-3^q)). Equality of powers only occurs for the empty word, irrelevant to growth.

For r=1 no u<r exists, giving the original source obstruction. For r=2, u=1 and words to 2 are h=2j+1,q=j+1; t>=1 allows j=0,1 only, because for j>=2 the positive integral denominator 2^h-3^q excludes t>=1. For r outside the terminal cycle, if all smaller starts have been verified to reach 1, each smaller u can hit r at most once. Their finite catalog is therefore exact for unbounded lift t, and its max odd count bounds all smaller ancestors on the corresponding full-slope congruence classes.

Replay for 3<=r<=2000, all starts <=2000 verified hitting shortcut cycle {1,2}: 10,497 smaller-start marked words; 10,210 nominally growing words; 287 contracting words, all require t=0; 1,063 targets admit no smaller ancestor. Maximum q=57 at (u,r,h)=(871,1154,90). Maximum credit 7q-4h=43 at (u,r,q,h)=(27,1154,33,47). In particular q>=58 cannot give a smaller predecessor for ANY y=r+3^q t, 3<=r<=2000, t>=0, if the predecessor path has exactly q odd inputs. On nominal growing branches 7q-4h>(7-4 log_2 3)q. This is a literal marked finite terminal theorem; it does not handle arbitrary r, arbitrary q, or establish integer Collatz.

Replay: marked-port-and-terminal-replay.py (same directory). Reports in Slack: 1798812622.188659, 1798812729.593179, 1798812755.372589.
