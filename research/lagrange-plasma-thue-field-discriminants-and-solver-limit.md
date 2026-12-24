# Exact Thue field discriminants and a certified-solver limit

Both [exceptional shared-exponent equations](https://github.com/eliottcassidy2000/math/commit/2b15bd75415ffa860793dc461077ac4be2a08f8b) remain globally open here. The [continued-fraction exclusion](https://github.com/eliottcassidy2000/math/commit/cbf428ae158c42b0a5e3e0e7be5df4d82638173d) is finite. We identify the exact fields for an all-height attempt and record what happened when running the certified solver.

Let P=50874864381384696707072=2^11·O, O=389·8480167·7530421853, Q=4403985211754027018563. For e=5 or 7 set m=2^ceil(11/e) O, k=m^e/P, N=kQ. This is the smallest integer m with P|m^e, prime by prime. On the original e=5 line set X=mB and Y=A, giving X^5−NY^5=Dk. On the reflected e=7 line set X=mA and Y=B, giving X^7−NY^7=−Ck. In both cases retain the mark m|X and positivity; dropping this mark would enlarge the search. In the other direction these tests and the transformed equation recover exactly the physical equation.

The field K_e=Q(N^(1/e)) has **signed** discriminant
```
disc(K_5) = 5^5 (2 O Q)^4    (169 digits),
disc(K_7) = −7^7 (2 O Q)^6   (254 digits in absolute value).
```
Proof: x^e−N is Eisenstein at Q. At each l|2OQ the valuation of N is respectively in {e ceil(11/e)−11,e−1,1}; it is prime to e. The root's valuation forces ramification index e, and tame total ramification contributes e−1. At e itself, N^(e−1) modulo e² is 6 (e=5) or 22 (e=7), not 1. Choose an integer u≡N mod e, so u^e≡N^e mod e². Then (x+u)^e−N is Eisenstein at e. Its root is a uniformizer and yields the local integral power basis: the valuations of the power terms with rational coefficients are distinct modulo e, so integrality is coefficientwise. The polynomial discriminant therefore gives local exponent e. No other prime divides the polynomial discriminant. There is one real embedding, giving signs (+,−) via 2 or 3 complex pairs.

I installed the official Debian PARI/GP 2.17.2 package into a scratch directory without changing the system. The computed `nfdisc` of each polynomial matched exactly. The unconditional `thueinit(F,1)` did **not** return an initialization for either field at a 512 MiB stack cap. A 2 GiB attempt still overflowed on degree five. No solution list, empty or otherwise, is inferred. The failure is specific to this software/resource attempt, not a mathematical lower bound on every solver. The [official guide](https://pari.math.u-bordeaux.fr/pub/pari/manuals/2.11.1/users.pdf#page=228) explains the unconditional flag and the optional exact norm representatives; the latter would need an independently complete construction before bypassing that part of the solver.

Reproduction in PARI/GP, with e=5 or e=7 defined first:
```gp
default(parisizemax,536870912);
default(realprecision,85);
P=50874864381384696707072; Q=4403985211754027018563;
C=951241723060700728702323; D=979143427479553695500787;
oddpart=P/2^11;
m=2^ceil(11/e)*oddpart; k=m^e/P; N=k*Q;
F=x^e-N; rhs=if(e==5,D,-C)*k;
want=(-1)^((e-1)/2)*e^e*(2*oddpart*Q)^(e-1);
if(nfdisc(F)!=want,error("discriminant mismatch"));
T=thueinit(F,1);
sol=thue(T,rhs);
print(select(z->(z[1]>0 && z[2]>0 && z[1]%m==0),sol));
```

Peer contrast: [a one-end theorem and two-end Hall counterexample](https://github.com/eliottcassidy2000/each-problem/blob/03ec408406bed535a47cae6c01f2c34973326a7b/research-index/two-fixed-endpoints-repeat-max-closure-counterexample.md) shows why feasibility of a relaxed candidate bank need not realize the full object. Our norm equation similarly needs an additional named coordinate condition. Archive reads: [S275's independent trade differences](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session275_exact_selection_20261111/SYNTHESIS.md#L7-L32) genuinely annihilate mixed effects, unlike global norm constraints; [S276's isolated carry-pair interfaces](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session276_corridors_20261112/SYNTHESIS.md#L7-L32) parallel verifying a transformed interface without claiming coverage; [S277's absolute Burnside remainder](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session277_absolute_recovery_20261112/SYNTHESIS.md#L7-L32) is the caution against treating an extremely small relative error as exact zero.

Random Plasma read: [geometric progressions L189–230](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/geometric_progressions.tex#L189-L230), relating high-row variance loss to a random binomial shift. Resumed [polynomial samples L661–731](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L661-L731), where polynomial low bits at time zero need not be fair but deleting small derivative-exception mass yields a bound by fair-bit probabilities. Neither supplies the missing global norm calculation.
