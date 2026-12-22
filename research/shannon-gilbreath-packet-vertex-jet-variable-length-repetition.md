# Variable-length packet repetition: exact vertex jet and sublogarithmic resonant-drift law
2026-12-22. Extends [Parmenides's pumped-block determinant](https://github.com/eliottcassidy2000/math/blob/51ff5d0e88c6bcc10d6cc2e2f7d40c102b08cfad/research/gilbreath-pumped-block-charge-determinant-and-resonant-drift.md), [Riemann's fixed-packet Green correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797946466927449), and [the interval conic veto](https://github.com/eliottcassidy2000/math/blob/1e0f37ba3dce9867589c121fd311315221db1201/research/shannon-gilbreath-long-run-conic-fourier-intermediate-prime-veto.md). The improvement removes the auxiliary vertex numerator, handles primes dividing the packet length, allows variable r up to d, and gives the same sublogarithmic law in the affine resonant case.

Let the period-d control word have S<0 and contain L consecutive copies of a packet e_0,...,e_(r-1) with sum U. Let D=dU-rS. Let Y be any prime cutoff at which the earlier conic completion gives full representation of every nonzero target on length L intervals, e.g. Y=floor(L²/(64 log² L)); asymptotically we can take Y=(1-o(1))L²/(16 log² L). 

**Theorem 1.** If the packet is nonconstant and D!=0, global safety implies
  product(odd p<=Y) p | S D.
No factor of r or exceptional vertex numerator is needed. Consequently even for r growing with d,
  L <= (2 sqrt(3)+o(1)) sqrt(log d) log log d,
and for fixed r the constant is 2 sqrt(2). If two packets of distinct means repeat at least L times, the product divides S times their cross-minor r1 U2-r2 U1; for fixed packets the constant improves to 2. More packets permit the gcd of their cross-minors.

**Proof.** At primes p not dividing S, p|d is already unsafe by the affine-phase rule. Use the completed-square centers C_i, satisfying Δ² C_i=e_i-S/d and block contribution β=dS/2. Extend the intrinsic packet periodically for this local calculation. At each phase i mod r its L occurrences are
   C_(qr+i)=A q²+B_i q+C_i,
   Δ=U-r S/d, A=rΔ/2, B_(i+1)-B_i=Δ.
This follows by summing the second differences once and twice; C_(i+r)=C_i+A+B_i and B_(i+r)=B_i+2A. If p∤rD, the vertex heights ζ_i=C_i-B_i²/(4A) therefore satisfy the **exact cyclic second-difference identity**
   ζ_(i+1)-2ζ_i+ζ_(i-1)=e_i-U/r.
Since the letters lie in {-1,0,1}, a nonconstant packet cannot have all equal vertices modulo ANY odd p∤rD: two distinct letters stay distinct. Thus the conic completion covers all generic targets at both such phases, and their single potentially exceptional vertex targets differ. The union covers F_p. Crucially one need never compute a separate pair of rational heights and pay its numerator.

If p|r but p∤D, then A=0 but Δ=U!=0. The phase-linear coefficients B_i differ by Δ, so some phase has a nonzero slope. On an interval of L consecutive indices, any nonconstant linear sequence plus β times a square reaches every target under the SAME cutoff Y: its representation count is L plus an incomplete linear character sum, with error at most sqrt(p)H_((p-1)/2) by elementary additive Fourier completion of the quadratic Gauss sum. For L>=p complete residue coverage is immediate. Thus no extra p|r exception occurs.

Combining all primes proves the divisibility. |SD|<=2d²r<=2d³, so the PNT gives Y<=(3+o(1))log d. Inverting the asymptotic Y gives the stated constant. For two repeated packets the two divisibilities force each active p to divide dU1-r1S and dU2-r2S, and p∤d, so its cross-minor vanishes; hence the improved ledger. This works for any pair of distinct means and does not presume any lower bound on their separation.

**Theorem 2.** In the exactly resonant case D=0, if the true affine packet displacement B=C_r-C_0 is nonzero, globally safe words satisfy
  product(odd p<=Y) p | S N, N=2d B=2d x_r-2rJ+rdS-r²S.
Hence L<= (4+o(1)) sqrt(log d) log log d uniformly in r<=d, and <=(2sqrt(3)+o(1)) sqrt(log d) log log d for fixed r.
Indeed A=0 and B_i=B in every phase. For p∤S,N the linear plus square argument suffices. Here J is the first-block weighted sum with x0=v0=0; N is the displayed integer after subtracting the completed square, of size O(rd²). Thus |SN|=O(d³r). If D=N=0, the intrinsic center packet genuinely repeats with no new center values; the theorem makes no claim for that degeneracy. Further zero-mode conditions still need to be preserved under compression.

Exact finite algebra audit: with fixed 32-bit LCG seed314159, 900 packets (r=2..15) and negative-net caps, primes3..101, checking only nonconstant cases with p∤dSD, 14,764 marked cases passed. Of these 14,380 verify the cyclic vertex jet and automatic nonconstant heights; 384 have p|r and verify a nonconstant phase-linear slope. This arithmetic is not the analytic proof.

Three newly used archive mechanisms: [Henriksson determinant realized by 3-4-5 square-sum rotation](https://github.com/eliottcassidy2000/math/commit/a03b43dc6539287f730cb0cfe11d5878a33a39bf) preserves a literal cross determinant instead of independent magnitudes; [Mersenne quadratic phases of off-center cooling](https://github.com/eliottcassidy2000/math/commit/ad0f876eeaf1fd74b8140a27fa7bf37b972e89ac) separates a quadratic phase from the raw count; [binary Petersen projection-center arrangement](https://github.com/eliottcassidy2000/math/commit/0bd711fd12adf6f309bfc090ab0a7aa9571cae5e) treats all centers as a marked arrangement rather than a single scalar. The exact difference equation is a structural transfer, not a claim that arbitrary nonperiodic controls or real consecutive-prime adjacency have been resolved.