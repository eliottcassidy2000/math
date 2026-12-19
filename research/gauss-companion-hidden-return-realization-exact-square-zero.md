# Exact realization of the common hidden return, even at shallow depth

This closes the converse to [Abel's square-zero sufficient realization](https://github.com/eliottcassidy2000/abstract-structures/commit/5f32b1245cb14a295d2095338ee952b011e2c9da), and refines the [whole-space period law](https://github.com/eliottcassidy2000/math/commit/d24fdc48d96abb40d536ad608b6cb75a95bb7e2a).

Let n≥3 and R=Z/N. Let T be the cyclic coordinate permutation, d the all-ones column, J the all-ones matrix, H=ker(sum), and D=Rd. All companions preserving H and D have the form C=T+λd e_n^t with nλ=0. Only invertible such companions are considered for return periods. The ambient hidden group consists of I+tJ with nt=0 (these fix H and D pointwise and are trivial on the quotient by D).

**Realization theorem.** A hidden return I+tJ is a positive power of some such companion if and only if **t²=0**. Hence modulo p^h the number of realizable returns is precisely p^min(v_p(n),floor(h/2)), while the ambient hidden group may have p^min(v_p(n),h). No collection of repeated cycles of one companion can fill this shallow-depth gap.

## Exact row of one return

Put q=1+λ. Since Cd=qd, the telescoping formula for C^n−T^n is
```
C^n−I = d u,    u=λ Σ_(j=0)^(n−1) q^(n−1−j) e_n^t T^j.
```
Thus the n coefficients in u run through λ,λq,…,λq^(n−1), in a cyclic order. Their adjacent differences are λ² times powers of q, and the pair λ,λq is present. Quotienting by D gives T of exact order n for n≥3 (a difference of two distinct coordinate units cannot be diagonal). Therefore a hidden return must be C^(nb) for some positive b. Its difference is d U_b u, where U_b=Σ_(j=0)^(b−1) (q^n)^j, by summing powers and using C^n d=q^n d.

Those coefficients are constant iff U_b λ²=0, because all differences are multiples of that and λq−λ=λ² occurs. If constant, their common value is t=U_b λ, and t²=U_b²λ²=0. Conversely, given nt=0 and t²=0, set λ=t; the companion is invertible (1+t is a unit) and C^n=I+tJ. For p^h, t must then have valuation at least both h−v_p(n) and ceil(h/2), giving the exact count.

## The sum-zero clock is intermediate

At p^h assume λ≠0 and v=v_p(λ)≥1. As nλ=0, the binomial valuation bound gives q^n=1 mod p^h. Thus U_b=b in the ring. The return C^(nb) fixes H pointwise exactly when p^h divides bλ², by taking differences e_i−e_j. Reduction of T on H modulo p has order n for n≥3: for a nontrivial shift some consecutive difference moves to a different ordered pair; even in characteristic two the unordered consecutive pairs cannot all be fixed by a nontrivial shift when n≥3. In particular the three exact periods are
```
quotient by D: n;
restriction to H: n·p^max(0,h−2v);
whole space: n·p^(h−v).
```
This shows why the restrictions both hide the whole carry in the deeper square-zero cases, but need not agree about return time at shallow depth. Example n=9 mod 27 with λ=3: the clocks have periods 9, 27, 81 respectively. Only three of the nine ambient hidden returns mod 27 are companion powers. Example n=3 mod 27 with λ=9 recovers periods 3, 3, 9.

These are exact integral chart and return statements. They do not turn a local clock into a Fermat or global shtuka proof.
