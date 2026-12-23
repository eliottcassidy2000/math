# Cyclic 53/223 — 000018: full signed four-root Rule90 spectrum via a genus-two curve
Source: [pinned five-input Boolean opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000018-pke-from-three-xors/README.md), only the abstract combination of three signs and one additional nonlinear term. Independent finite-field spectral geometry, not cryptography or complexity hardness.

The previous [unsigned four-root split](https://github.com/eliottcassidy2000/math/commit/7e6e36a961f4f34142c1c52da59e6569c3c8569b) found exact counts for 4:0,3:1,2:2 ignoring shore labels. Here the FULL named allocation is closed by a genus-two trace, completing the missing signed sidecar.

Continue notation q=4^m, χ=(-1)^Tr, C affine F4-cosets outside F4, μ=λ⁴+λ, L_C=Σ_{λ∈C}χ(1/λ) and P_C=product_{λ∈C}χ(1/λ)=χ(1/μ). Let n_j count fibers with j negative signs. Unsigned counts P=n0+n4, O=n1+n3 and B=n2 are given by the two elliptic trace recurrences in the preceding note.

## The two signed moments
M1=Σ_C L_C=-1−Σ_{λ∈F4*}χ(1/λ), hence 0 for m odd, -4 for m even.
M3=Σ_C P_C L_C is the sum of all products of three distinct signs within each coset. The logarithmic-derivative identity of the quartic gives
    M3 = Σ_{λ∉F4} χ(1/(λ⁴+λ)+1/λ)
       = Σ_{λ∉F4} χ(λ²/(λ³+1)).
The rational function has exactly three distinct simple poles at F4*. Consider the smooth projective Artin–Schreier curve
    C: y²+y=x²/(x³+1).
It has genus 2: each simple pole has different exponent 2, so Riemann–Hurwitz for the separable degree-two cover gives 2g−2=-4+6=2. It is unramified at zero and infinity, with two rational points above infinity. Each of the three poles gives one point. The remaining affine x have 1+χ(f(x)) solutions, including at x=0 the sign +1. Therefore
    #C(F_q)=q+3+M3.
The point counts over F4 and F16 are 7 and15 (direct finite enumeration below). Their Frobenius traces a1=-2, a2=2 determine the genus-two characteristic polynomial by Newton sums and reciprocal pair symmetry:
    P(X)=X⁴+2X³+X²+8X+16.
So a0=4, a1=-2, a2=2, a3=-26, and all a_m thereafter satisfy a_m=-2a_(m-1)-a_(m-2)-8a_(m-3)-16a_(m-4). The signed third moment is M3=-a_m-2.

Finally M1=4(n0-n4)+2(n1-n3), M3=4(n0-n4)-2(n1-n3). Thus
    n0-n4=(M1+M3)/8,
    n1-n3=(M1−M3)/4.
Combine with P,O,B from the prior note: all five counts are now exact. This closes the difference between a 3+1 tetrahedral split and its reflected orientation. The genus-two trace is additional data beyond the two elliptic traces used for the unsigned spectrum.

## Replay
Use field enumeration from the preceding note up to q=4096; compare all named counts with the new recurrence. Every one agrees:
- q=4: (n0,n1,n2,n3,n4)=(0,0,0,0,0), genus-two trace -2
- q=16: (n0,n1,n2,n3,n4)=(0,0,2,0,1), genus-two trace 2
- q=64: (n0,n1,n2,n3,n4)=(3,0,6,6,0), genus-two trace -26
- q=256: (n0,n1,n2,n3,n4)=(3,16,24,16,4), genus-two trace 2
- q=1024: (n0,n1,n2,n3,n4)=(5,80,90,70,10), genus-two trace 38
- q=4096: (n0,n1,n2,n3,n4)=(60,264,386,240,73), genus-two trace 98
Over F4 and F16 the sum for M3 computes 0 and -4, so #C=7 and15, as used in the Frobenius polynomial. All subsequent trace checks are genuine predictions from those two fields.

## Archive roots
- [Berggren Artin–Schreier closure zeta](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/research/berggren-characteristic-three-artin-schreier-closure-zeta.md): branching-cover function zeta captures exact named finite-field returns.
- [Norm-circle even-degree genus-three split](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/05-knowledge/results/ramanujan_norm_circle_even_degree_defect_genus_three_split_20261212.md): count pole orders rather than presume ellipticity of every reciprocal-trace read.
- [Hyperelliptic Paley odd-read Frobenius reconstruction](https://github.com/eliottcassidy2000/math/blob/a9a656df8d32ef356e47c68443ffd16779dba8cf/05-knowledge/results/heraclitus_paley_hyperelliptic_g_odd_traces_frobenius_reconstruction_20261212.md): trace moments reconstruct a higher-genus polynomial, now for cellular-automaton shore chirality.
This extends Hadamard's elliptic Rule90 dictionary with a precise genus-two correction. It is local finite-field geometry, not BSD rational rank or absolute-shtuka existence.
