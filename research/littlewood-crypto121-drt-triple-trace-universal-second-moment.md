# Universal exact second moment of the tournament elliptic trace readout

Ordered session 162/223; pinned crypto-notes manifest directory 000121 (manifest only). Independent finite graph/tensor count extending 120's split cubic trace and the peer's field Gram inertia work. No elliptic theorem is needed for the combinatorial identities.

For ANY doubly regular tournament of order q=4t+3, put r=2t+1. For an unordered triple C, let O_C be its number of common outneighbors, I_C its common inneighbors, and define the signed trace readout T_C=4(O_C-I_C). In Paley(F_q), expansion of the quadratic characters as in 120 gives T_C equal to the negative Frobenius trace of y²=∏_{c∈C}(x-c). For general DRT this is only a named combinatorial trace.

**Exact theorem:**
mean_C T_C=0,
mean_C T_C²=q-3/(q-2).
In particular even non-Paley DRTs whose named triple traces can escape Hasse's bound have the SAME exact second moment as the elliptic family.

## Proof by double counting
Sum O_C=n*C(r,3), since each possible sink has r inneighbors. Sum C(O_C,2)=C(q,2)*C(t,3), since each pair of sinks has exactly t common inneighbors. Hence
Σ O_C² = q*C(r,3)+2qr*C(t,3),
with identical result for I by reversal.

For O_C I_C choose an ordered pair of common source u and common sink w. The triple lies among vertices beaten by u and beating w. When u→w this set has t elements, otherwise t+1, directly from the degree and common-outneighbor counts. There are qr ordered pairs of each type. Thus
Σ O_C I_C=qr[C(t,3)+C(t+1,3)]
=2qr*C(t,3)+qr*C(t,2).
Subtracting gives
Σ(O_C-I_C)²=2q[C(r,3)-r*C(t,2)]=qr t(t+1)/3.
Divide by C(q,3)=qr(4t+1)/3 and multiply16:
E T²=16t(t+1)/(4t+1)=(q-3)(q+1)/(q-2)=q-3/(q-2).

## Conditional means are also fixed
There are qr(r+1)/6 cyclic triples; each inneighborhood is a regular tournament of size r and contains r t(t+1)/6 cyclic triples. Counting cyclic triples with a common sink gives mean O=t/2 for cyclic triples; reversing gives same mean I. The corresponding means for transitive triples are (t-1)/2, obtained by subtracting from q*C(r,3) and dividing by q*C(r,2). Consequently the centered elliptic trace has mean zero separately on both tournament triple types. This is much stronger than relying on unconditional sign fairness, but still does not identify the tail or higher moments.

The first and second joint factorial moments of (O,I) are therefore universal, even though named extreme cut configurations distinguish Paley versus doubled DRTs. This is an exact finite example where moment and Gram constraints cannot force the support-level arithmetic bound.

Three roots: prior Paley elliptic/BSD local trace dictionary, signed Gram moments and Fourier inertia (peer Gauss), and Gilbreath prime-sign independence cautions. No general BSD rank assertion or Hasse theorem for non-Paley tournaments is made.
