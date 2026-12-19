# Once the delayed plane activates: every critical value at every depth

Complete the inhomogeneous part of [Euler's two-scale parity census](https://github.com/eliottcassidy2000/math/blob/2e055f7cb9cd2773deae3b28221549c8f7a3f624/research/markoff-wild-two-scale-density-parity.md) in the [wild marked normal form](https://github.com/eliottcassidy2000/math/blob/a9c8189532f804864e50c7774ae222beef68627c/research/markoff-hurwitz-critical-wild-mixed-two-scale-normal-form.md). This is an integral extension of the finite-field viewpoint in [Abdón et al.](https://arxiv.org/html/2612.27711v1).

Write d−W²+3^s UV=0 on the normalized deep ball, s≥0. If v_3(d)≥s and n=s+k≥s, put j=ceil(s/2), e=2j−s and D=d/3^s. The exact normalized density at depth n is
```
3^n Pr(d−W²+3^s UV=0 mod 3^n) = 3^floor(s/2) C_(e,k)(D),
C_(e,k)(D)=3^k Pr(3^e w²−UV=D mod 3^k).
```
Indeed W must belong to 3^j Z_3; substitution and division consume just this factor of Haar mass and s digits of the modulus. At n≤s with v_3(d)≥s the answer is the elementary square-only count. When v_3(d)<s the low target either dies or has the square-root density already proved by Euler. The original m=1 form, which has the plane earlier than the square, reduces directly to C_(1,k) after dividing by 3^4 and testing divisibility of the critical value.

## Uniform finite-depth recursion

Use A_k=C_(0,k), B_k=C_(1,k) and the quadratic character χ on F_3, with χ(0)=0. The depth-zero density is 1 for both. At depth one,
```
A_1(D)=1+χ(D)/3,
B_1(D)= 2/3 if 3∤D, 5/3 otherwise.
```
For k≥2,
```
A_k(D)=
  1+χ(D)/3                         if 3∤D,
  8/9                              if v_3(D)=1,
  8/9 + A_(k−2)(D/9)/3             if 9|D;

B_k(D)=
  2/3                              if 3∤D,
  4/3 + (1+χ(D/3))/3               if v_3(D)=1,
  4/3 + B_(k−2)(D/9)/3             if 9|D.
```
For A, the finite-field fiber has 9+3χ(D) points. A nonzero target is smooth, and for target zero the eight nonzero solutions each contribute 1/9 to the normalized density. The origin can lift only if 9|D, then costs a Haar factor 3^(−3) and releases two modulus digits, giving the multiplier 1/3. For B, a unit target gives six smooth solutions. At target zero mod 3 there are twelve smooth solutions and a singular line U=V=0. On that line put U=3u,V=3v. If v_3(D)=1 the resulting residual equation w²=D/3+3uv either has two smooth square roots in w or none for every u,v. Its mean density contributes (1+χ(D/3))/3 after the one gained modulus digit. If 9|D, force w=3w' too, returning to the original B form two digits lower. Direct exhaustive counts checked all 78 combinations of e, depth 1–3, and target residue.

## Closed limiting law

For finite v_3(D) write D=3^h d₀ with d₀ a unit and ε=χ(d₀). The limits are
```
h=2j:    A=4/3 + (ε−1)·3^(−j)/3;   B=2 − (4/3)·3^(−j);
h=2j+1:  A=4/3·(1−3^(−j−1));       B=2 + (ε−1)·3^(−j)/3.
```
At D=0 they are 4/3 and 2. Thus the plane's activation does not wash out the target entirely: a unit square class survives exactly on one valuation parity, and the other parity keeps the valuation but forgets the square class. The role reverses when the square and plane are shifted by one relative digit. For nonzero targets the displayed value is already exact at every depth k≥h+1.

The [marked integer gluing](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keeps valuations and the remaining comparison datum separate; the [Frobenius–Smith Cayley filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) motivates counting what is invisible on each earlier layer; the [first-hit carry chart](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) separates terminal failure from later identical counts. Here the exact two-level restart and the parity of the target determine the lifted density. No global height statement follows.
