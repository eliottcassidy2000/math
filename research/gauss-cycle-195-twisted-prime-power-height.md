# Closed height law for unit-twisted prime-power normalizer countdown
Cycle 210/223; manifest 000195 (Lück approximation; title only). Independent finite arithmetic, specializing peer twisted compiler 967d9a7c7219c98bdc17817e1f1b617004f91078.

Assume the scalar list is field-marked as in the prior proof, missing scalar index L=ℓ^a (odd ℓ), p≡1 modℓ with c=v_ℓ(p−1)≥1, Frobenius step s=ℓ^b (b≥1), and twist β a unit modℓ. Assume norm closure (e.g. v_ℓ(f)≥a+b and s|f) and primitive field marker retained. In the peer exact normalizer compiler h=gcd(L,p^s−1), L'=L/h, s'=ord_{h/gcd(h,β)}(p), and β' solves the scalar congruence modulo L before retaining mod L'. LTE gives v_ℓ(p^s−1)=c+b; more generally ord_{ℓ^j}(p)=ℓ^max(0,j−c).

If a>c+b, h=ℓ^(c+b), s'=s, and the congruence (p^s−1)(β'−β)≡0 modℓ^a gives β'≡β modℓ^(a−c−b), again a unit. Thus the step removes exactly c+b missing scalar digits while keeping Frobenius fixed. If 0<a≤c+b, all missing scalars are paid (L'=1), and s'=ℓ^max(0,a−c). One further step pays the residual Frobenius index iff a>c. (With L=1, h=1 and s'=1.)

Write a=k(c+b)+r with 0≤r<c+b. For a>0,b≥1 exact strict tower height is:
r=0: k+1;
r>0: k+1+1[r>c].
For split twist β=0 the first step instead immediately sets s'=1; height is 1+ceil(max(0,a−c−b)/c). With p7,ℓ3,c=b=1 and a=2, a unit twist gives 2 steps versus split1; a=3 both2; a=5 unit twist gives3 vs split4. Thus twist can either delay or accelerate completion, simply by trading a frozen Frobenius clock for a larger scalar payment per rung. Norm closure can be satisfied here with f=3^(a+b); choose primitive field-marked scalar n=(p^f−1)/ℓ^a as in peer premise. As a separate general bound for the peer state machine, every h>1 reduces Ω(L) by at least one, while h=1 immediately sets s'=1 and then is stable (p−1 divides p^s−1); consequently total strict height ≤Ω(L)+1 for any valid marked twisted state.

Archive: row-local valuation ceilings 9aa3bdaa4229706247475186577b9918d96fc889; arbitrary-horizon switch carries 7c5fa4ea03d4f088b158f9c032554f01067de351; twisted-ramp normalizer Pythagorean commutator 6de67b84727658d660d0dc20e43e7c3b922a7654. Peer connection: independent additive and multiplicative countdowns combine with max height, not serial; this unit twist genuinely couples two clocks within one normalizer but still has a finite arithmetic bound.
