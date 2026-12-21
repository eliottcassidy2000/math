# Shift the height, not just the potential: the exact Collatz envelope rate at b=1.819

Extend the [joint scalar envelope](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/collatz-joint-envelope-shifted-potential-exact-decay-exponent.md) and the [constant-subtraction intercept b=3](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/euler-collatz-exact-exponent-lower-height-intercept.md). Keep W=max((1+1/λ)A,A+B/b). The shortcut affine recurrence bounds the scalar transitions by W/2 and 3W/2+d with d=1/(2b), and kills at W≤1. Work in the fair parity-tail model of the cited notes.

**Theorem.** The same exact exponential rate ρ holds at the weaker intercept **n>λK+1819/1000** and at every larger intercept. If q=log(log(2)/log(3/2))/log(3) and ρ=((1/2)^q+(3/2)^q)/2, then
```
Pr(not certified by t) ≤ [(1+1/λ−s)/(1−s)]^q · ρ^t,
s=7283/10000.
```
The cyclic-rotation lower bound is unchanged, so lim log Pr/t=log ρ on the same envelope. Neither this nor the earlier result proves descent for each integer.

## Proof

Use V(W)=(W−s)^q while W>1, zero on a killed branch. Put z=W−s. The encoded even and odd heights, before their qth powers, are
```
z/2 − s/2,              3z/2 + d+s/2.
```
For W>2 both quantities are nonnegative. Concavity about the corresponding multiplicative points gives the high-zone expectation bound
```
ρ z^q + (q/2) z^(q−1)
  [ −(s/2)(1/2)^(q−1) + (d+s/2)(3/2)^(q−1) ].
```
The added coefficient is nonpositive if s(3^(1−q)−1)≥1/b. Thus moving the height origin allows the negative even correction to pay for the positive odd correction, without subtracting a constant from W^q.

For 1<W≤2 the even branch is killed. On the odd branch, (3W/2+d−s)/(W−s)=3/2+(d+s/2)/(W−s) is decreasing. The required low-zone inequality follows from its limiting value at W=1:
```
((3/2+d−s)/(1−s))^q ≤ 2ρ.
```
The exact arithmetic check below verifies both conditions for the stated rational b,s, and increasing b decreases d. On survival V≥(1−s)^q. Start with W_0=1+1/λ and iterate the conditional bound.

For the lower bound choose words with ceil(t log_3 2) odd shortcut steps. Rotate each after a minimum log-multiplier prefix so all multiplicative prefixes A≥1. They stay above the certificate threshold independent of b, and each cycle contributes with multiplicity at most t. The resulting binomial lower estimate yields the same exponential rate, as in the parent proof. This is a limit about word mass, not about the deterministic parity sequence of any one integer.

## Fully rational certification

Let R=log(2)/log(3/2)=3^q. The integer inequalities below certify 1.7095<R<1.70952 and q<0.4881. The upper bound on R suffices for s(3/R−1)≥1/b. For the low zone use twice the displayed ratio, bounded above by 1541/200; its power at 4881/10000 is strictly smaller than 2.7095<1+R=2^q·2ρ. All constants are certified without floating point.
```js
const B=1819n,D=1000n,S=7283n,T=10000n;
// b=B/D, s=S/T, d=D/(2B).
if(!(2n**27095n>3n**17095n && 2n**270952n<3n**170952n))throw Error("log ratio");
if(!(170952n**10000n<3n**4881n*100000n**10000n))throw Error("q upper");
if(!(B*S*(300000n-170952n)>D*T*170952n))throw Error("high condition");
// 2(3/2+d−s)/(1−s) = (3BT+DT−2BS)/(B(T−S)).
if(!((3n*B*T+D*T-2n*B*S)*200n<1541n*B*(T-S)))throw Error("odd child bound");
if(!(1541n**4881n*10000n**10000n<27095n**10000n*200n**4881n))throw Error("low condition");
```

If s is chosen to make the high-zone tangent coefficient zero, the resulting sufficient intercept can also be expressed as (1/2+(M−1)/(3^(1−q)−1))/(M−3/2), M=(2ρ)^(1/q), about 1.81849646. This is a feasibility edge of this tangent certificate, not a lower bound on other proofs. It is the same distinction as the archive's [literal wedge and first crossing](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md): shifting the readout chart does not change the marked trajectory. The [fixed-ancestry Gilbreath ramps](https://github.com/eliottcassidy2000/math/blob/14515b3ba99f468a5aa05ce3e1544ac1416b2a76/research/weil-gilbreath-full-apex-dense-fiber-exact-area.md) likewise distinguish moving the origin from subtracting a quantity from a final count.
