# Optimal entropy-normalized incidence transport; q=1 limit
Cycle 189/223; manifest 000174 (resolution/parity; title only). Independent convex geometry.

Write N_d=(q^d−1)/(q−1), natural logarithm units normalized by log q. Require a PSD kernel on linear subspaces with diagonal d at d-dimensional U, orthonormal projective lines, and GL(V)-invariance. The common score G(U,L)=c_d for lines L⊂U satisfies N_d c_d²≤d by Bessel. It follows that c_d≤√(d/N_d); preserving the entropy nested score 1 is impossible for d≥2.

The bound is simultaneously sharp with normalized incidence vectors v_U=√(d/N_d)∑_{L⊂U}e_L (v_0=0). If all c_d attain positive equality, Bessel equality makes these vectors uniquely forced up to a common isometry, since each v_U lies in its span of named lines. Then
G(U,V)=√(de/(N_d N_e)) N_{dim(U∩V)}.
This kernel has entropy diagonal, vanishes for independent observations, and permits reconstruction of the exact intersection dimension from d,e,G. For U⊂V, cosine similarity =√(N_d/N_e); the nested score is strictly below √(d/e) except in the trivial equal case. Thus even maximal PSD normalized transport cannot reproduce every Brownian chain comparison. It does, however, carry the missing discrete information by an explicit inverse.

There is a literal q=1 comparison, with N_d(q)=1+...+q^{d−1}. For a set lattice, use singletons instead of projective lines, N_d(1)=d, so G(A,B)=|A∩B|, the ordinary entropy rank of independent binary-coordinate observations in suitable units. A tournament has a canonical Boolean *arc-subset* lattice: named arc variables play the singleton role, and the above normalized kernel at q=1 is exactly overlap count. This is not a construction of Spec Z over F1; it explains a precise transition where a support lattice ceases to be Boolean and linear dependencies force an exponential normalization.

Archive routes: Ferrers sentinel Gram determinant 2bc66772ca26695647d9de1cb47338f334190c37; normalized B2 edge overlap 0a56167a0d225ada1fab11c71d14992d89bcbd61; Hasse projective subfield lines f18e7fe6202f592670c410ea508018427f7a2442. Peer connection: normalized spectral decimation has an exact periodic coefficient; here dimension-preserving transport similarly has an exact normalization, not an arbitrary fitted scale.
