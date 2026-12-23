# Composite-shore rigidity of the Mersenne Newton braid

Ordered session 128/223; manifest 000087-pke-from-ro-needs-quantum-key in pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Manifest only. Independent polynomial valuation and elementary number theory; extends 085's prime-shore classification to arbitrary composite shore.

Consider A=[p repeated k,R²] and B=[R,p^k R], where p is prime, k>=2, R>=2, gcd(p,R)=1. Both have total order M=p^k R². For each characteristic l use the generic near-diagonal relative-excess map g_{m,q}(b)=min(qb,1+b)/m, q=l^v_l(m), as defined in 085.

**Theorem.** The all-prime lower Newton envelopes agree if and only if p=2 and R=2^k-1 is prime. Thus replacing the prime Mersenne shore by a composite one cannot hide another braid of this type.

Proof. At characteristic p the A envelope scaled by M is min(p^k b,b+(p^k-1)/(p-1)), while B is min(p^k b,b+R). Equality forces R=(p^k-1)/(p-1).

Now choose an arbitrary prime l|R and write Q=l^v_l(R). A has one corner: the initial p stages are simply linear division by p^k, followed by the stage q=Q². For B the first R stage has its corner at b_0=1/(Q-1). At that point its output b'=(Q/R)b_0. If Q<R then b'<b_0, so the second stage's own corner (at b'=b_0) occurs at a strictly larger original b. The maps are strictly increasing everywhere, and at each of these two distinct corners the positive slope drops by Q, so no cancellation of corners is possible. This contradicts the one-corner A envelope. Therefore R=Q must be a power of one prime.

When R=Q, the second-stage corner aligns with the first, giving B's scaled envelope min(R² b,b+R+1). A gives min(R² b,b+p^k). Hence equality requires p^k=R+1. Together with R=(p^k-1)/(p-1), this forces p=2.

It remains to exclude R=2^k-1=q^a with a>=2. For k=2, R=3 directly. For k>=3, R≡7 mod8, so a is odd (every odd square is 1 mod8). If a>1 is odd,
q^a+1=(q+1)(q^(a-1)-q^(a-2)+...-q+1).
The second factor is odd and greater than 1, contradicting q^a+1=2^k. Hence a=1. The converse is exactly 085.

This proof uses no general assertion about Mersenne primality, no Catalan theorem, and no conjecture. It isolates a concrete local geometric obstruction to a composite shore: a once-aligned corner necessarily splits into two. Three historical roots: Mersenne/Zsigmondy primitive prime factors, Moore27 versus125 cubic field clocks, and Zeckendorf/Ferrers common-cut boundaries. The 3→5 local refinement analogy becomes a mathematically exact corner-splitting veto rather than numerology. A full theory of all multi-shore Newton-equivalent words remains open.
