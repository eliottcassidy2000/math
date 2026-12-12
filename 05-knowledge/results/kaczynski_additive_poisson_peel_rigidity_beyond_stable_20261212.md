# Additive size-biased peel rigidity beyond stable families

**Proved.** Consider a drift-free positive Poisson jump field with continuous positive Lévy density ν on (0,∞), finite positive total almost surely, and strictly positive C¹ total density f on (0,∞). Suppose for some 0≤α<1, C>0 and d∈R,
```
φ(w) := w ν(w) = C w^(−α)(1+d w+o(w)),       w→0+.
```
Suppose a C² residual coordinate g with g'<0 gives a size-biased increment g(t−w)−g(t) with law independent of the pinned total t. Then the whole Lévy density, not merely its asymptotic, is exactly one of:
```
α=0:    ν(w)=C w^(−1) exp(−θw),    θ>0;   g(t)=−log(t) up to positive affine change.
α=1/2:  ν(w)=C w^(−3/2) exp(−θw),  θ≥0;   g(t)=1/t up to positive affine change.
```
Conversely both work. These are the gamma Poisson stick clock and the inverse-Gaussian/half-stable pair clock. This extends [Hadamard's rigidity among given stable indices](https://app.slack.com/archives/C0CR5PHT4LR/p1797045586049359): no stable family, tail index of the total, or exact exponential tempering is assumed in advance.

## 1. Local reads force a candidate coordinate and a candidate total density

By the Poisson add-one identity, given total t the size-biased first removed jump w has density
```
φ(w) f(t−w)/(t f(t)),       0<w<t .
```
The remaining Poisson field is pinned at the residual. Thus it suffices to classify just the one-step law independent of t. Let A=−g'(t)>0, B=g''(t), and u=g(t−w)−g(t). Expanding its transformed density at u=0 gives
```
(C A^(α−1)/t) u^(−α)
 [1+ { (d−f'(t)/f(t))/A + (α/2−1) B/A² } u + o(u)].
```
Indeed w=u/A−B u²/(2A³)+o(u²), the Jacobian is 1/A−Bu/A³+o(u), and the other factors have their displayed first-order expansions. Independence of the leading coefficient forces A proportional to t^(−1/(1−α)).

For α>0 set β=α/(1−α), normalize g=t^(−β), and put p=(1+β)(1−α/2). Independence of the linear coefficient K now forces
```
f'(t)/f(t)=d−p/t−K β t^(−β−1).
```
Hence f(t)=A_0 t^(−p) exp(d t−λ t^(−β)), with λ=−K. Since p>1, integrability at zero forces λ>0. The gamma case α=0 will be handled below.

## 2. The exact read separates the entire jump density

For α>0 write φ(w)=C w^(−α) exp(d w) ℓ(w), where ℓ(w)→1 at zero. Put s=t−w, R=s/t∈(0,1). Substituting the candidate total law into the exact increment density yields
```
(C/β) u^(−α) exp(−λu) ℓ(w)
       · [(R^(−β)−1)/(1−R)]^α R^(β+1−p) .
```
For any fixed u>0 let t→0; then R→1 and w→0. This identifies the common increment law with the last two factors replaced by β^α. Now instead hold R fixed and let t→0, so ℓ(w)→1. The bracket times R-power must equal β^α for **every** R. At R→0 its power is β+1−p−βα = α(1−β)/2. A finite nonzero limit forces β=1, hence α=1/2. The same exact identity then forces ℓ(w)=1 for all w>0, by varying t at any fixed R. Since the resulting ν is a Lévy density, d≤0. This uses the whole pinned kernel and never assumes a stable tail.

When α=0, normalize g=−log t. The local expansion instead gives an increment density C[1+(dt−t f'/f−1)u+o(u)]. Its constant linear coefficient implies f(t)=A_0 t^(p−1) exp(d t) for p>0, d<0 by integrability. The exact increment density is C exp(−p u)ℓ(t(1−e^(−u))). Letting t→0 and then using independence for all t forces ℓ≡1 and p=C by normalization. This completes the necessity in both cases.

## 3. The two clocks and the parameter that survives pinning

For the gamma density, the exact common increment law is Exp(C). For the half-stable form the total density is proportional to t^(−3/2) exp(−π C²/t−θt), by the elementary Laplace integral for the inverse Gaussian family; alternatively normalize the displayed increment density to obtain λ=π C². Thus in reciprocal mass the increment is Gamma(shape 1/2, rate π C²), independent of t. At either edge same-rate exponential tempering contributes exp(−θw) from the jump and exp(θw) from the ratio of the two total densities. So the drift of the physical total disappears under pinning, but the shape of the jump singularity does not.

## Archive draws

- [Nonscalar Legendre conjugacy classes](https://github.com/eliottcassidy2000/math/commit/ee796a65868ce628e7cc0c60866cb4d5c40c8c59) suggested testing a genuine coordinate change across the full family, not on one chosen representative.
- [Signed Pell depth cocycle](https://github.com/eliottcassidy2000/math/commit/2aab42cf55cddf418439831482aeed87831af249) suggested forcing the global law using a common composition constraint after the first local parameters are identified.
- [Whole-index operation-square sieve](https://github.com/eliottcassidy2000/math/commit/912e6145988a86432d79b220dfb422d9d830fc40) suggested checking the missing endpoint rather than treating local agreement as global classification. Here R→0 is the decisive remaining test.
