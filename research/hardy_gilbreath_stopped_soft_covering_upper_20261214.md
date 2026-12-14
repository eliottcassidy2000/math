# Randomized Gilbreath forecast banks can beat the deterministic exponent

For the fair-parity iid cap-two model, a forecast bank at a known cut, uniform in all attainable histories, can achieve whole-future total variation at most ε with
```
O_q((1+log(1/ε))^4 ε^(-α(q))),
 B(q) = (2−3q*)/(1−q*),   q* = min(q,1−q),
 α(q) = 2/(3−log₂ B(q)).
```
Here 0<q*<1/2. At q=1/4 the exponent is 0.88376915…, strictly below the deterministic exponent 1. This does not attain [the common-information lower exponent 0.609526…](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d). It is a shared bank of laws with history-dependent mixture weights, not a bounded-state online filter or a model for primes.

## Bank for one observed gate length

Use the [Pascal cut atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/5f58e829c37c78418032d593bc1a4b9e0ec8cf78). At a fixed cut, for an all-even history, let j be the number of future even readings before the first 1. It has mass 2^(-j−1), independent of history. Conditional on that event, invert the triangular future-only Pascal block. In these coordinates the first j divided readings are a j-bit old-history offset x through a product BSC(q), and the remaining parity after the first 1 is fresh fair noise. This holds for any j at any cut: the future-input block is triangular with unit diagonal because the newest coordinate enters with coefficient one. The decoded history offset can depend on j and on the cut, which the bank allows. If q>1/2, complement the decoded channel outputs. Already-odd histories share a single separate law (future parity is fair and height two never returns).

Write q below for q*. Let a=(1−sqrt(1−2q))/2, so two independent bit flips of rate a compose to rate q. Denote by p_a(x|w) the product BSC(a). Draw K independent fair j-bit codewords W. For each x define the random unnormalized row
```
U_x(y) = K^(-1) sum_W 2^j p_a(x|W) p_a(y|W).
```
Its mean is P_x(y)=p_q(y|x), because a fair latent input with two independent BSC(a) outputs induces exactly the BSC(q) relation between them. The normalized row is a mixture of the K fixed output laws p_a(·|W) with x-dependent weights.

## A relative second moment and simultaneous histories

For one coordinate with x=0 put A=(1−a)^2, D=a². The sum over y of the second moment of the single-codeword term, divided by P_x(y), is
```
2(A²+D²)/(1−q) + 4AD/q = 2(1−q)−q²/(1−q)+q = B(q).
```
Here A+D=1−q and 4AD=q². Complementing proves it for x=1; all j coordinates tensorize. Thus weighted Cauchy–Schwarz and Jensen imply
```
E ||U_x−P_x||_1 ≤ sqrt(sum_y Var(U_x(y))/P_x(y)) ≤ B(q)^(j/2)/sqrt(K).
```
Normalization gives TV at most the unnormalized L1 error, since the difference of total masses costs at most that error again in L1. Taking K≥4 B(q)^j/δ² makes this TV≤δ with probability at least 1/2 for any fixed x. Try j+1 independent banks, or j+2 for slack: a union bound over 2^j inputs gives a positive probability each x has at least one good bank. Keep every codeword and let each x use one of its good banks. Thus a single shared bank of O((j+1) B(q)^j/δ²) states handles *every* x. The deterministic alternative stores one exact law per x and uses 2^j states.

## Mix the stopped strata before counting the states

Set L=ceil(log₂(2/ε)). Use the correct mixture weights 2^(-j−1) for each j=0,…,L−1. Encode the negligible tail j≥L in a dummy state (TV contribution at most 2^(−L)). At stratum j ask for δ_j=ε 2^j/L, which is below one and gives weighted contribution ε/(2L). For each state in a stratum, apply the same fixed decoding inverse, put a 1 at the specified stopping time and append independent fair parity. These operations do not increase TV, and make each state a valid whole-future law. Sum the state budgets
```
sum_(j<L) min(2^j, O((j+1)L² ε^(−2) (B/4)^j)).
```
Ignoring logarithms, the increasing and decreasing exponent lines cross at j=α log₂(1/ε). Bounding each of the L terms by a polynomial in L times ε^(−α) gives the stated bound; the two extra laws for tail and already-odd histories do not change it. The useful step is the *observable* gate length: short open gates need higher fidelity but support small exact banks, while late gates get bigger TV allowances. An ordinary single fixed-length simulation does not by itself give this bound for the stopped process.

## Replay

Numerically replays the closed-form first and second moment identities (27,300 row-entry checks). The existence proof uses exact scalar identities and the elementary expectation and union bounds above.
```js
// Node.js; check the spectral second moments before using the analytic bounds.
let checked=0;
for (const a of [1/16,1/8,1/4,1/3,3/8]) {
 const q=2*a*(1-a),J=(2-3*q)/(1-q);
 for(let j=1;j<=6;j++){
  const N=2**j, pop=x=>x?1+pop(x&(x-1)):0;
  const p=(t,x)=>{let d=pop(x);return t**d*(1-t)**(j-d);};
  for(let x=0;x<N;x++){
   let sum=0;
   for(let y=0;y<N;y++){
    let m1=0,m2=0;
    for(let w=0;w<N;w++){
     const v=N*p(a,x^w)*p(a,y^w);m1+=v/N;m2+=v*v/N;
    }
    const trueMass=p(q,x^y);
    if(Math.abs(m1-trueMass)>1e-12)throw Error("bad mean");
    sum+=m2/trueMass;checked++;
   }
   if(Math.abs(sum-J**j)>1e-10)throw Error("bad moment");
  }
 }
}
console.log(checked+" row-entry identities; exponent "+2/(3-Math.log2(5/3)));

```

Concurrent comparison: [Hadamard's copy-mark construction](https://github.com/eliottcassidy2000/math/commit/80db04e08a3f5bc036109584bf121e0443ac5eab) gives an explicit different bank that is stronger near fair bias. The construction here supplies a strict improvement over 1 at every fixed 0<q*<1/2, including q*=1/4; it need not be the better bound throughout the range.

## Optimality of the binary relative second moment

This second moment cannot be improved by replacing the fair latent bit with an arbitrary one-letter conditional-independence decomposition of the BSC joint law. Let W have any law under which X,Y are independent given W and both are marginally fair with sign correlation t=1−2q*≥0. Set u(W)=E[(-1)^X|W], v(W)=E[(-1)^Y|W]. For the importance estimator V_x(y)=2 P(X=x|W)P(Y=y|W), define J_x=Σ_y E[V_x(y)²]/P(Y=y|X=x). Directly summing the two equal-sign terms and the two opposite-sign terms gives, with the average over the fair x,
```
(J_0+J_1)/2 = [E((1+u²)(1+v²))−4t²]/(1−t²).
```
Indeed E[uv]=t, and the paired denominators are (1+t)/2 and (1−t)/2. Since E[u²+v²]≥2E|uv|≥2t and E[u²v²]≥t², the average, and thus the maximum over old bits, is at least (1+3t)/(1+t)=B(q). The symmetric latent bit with (u,v)=(√t,√t) or (−√t,−√t), each half the time, attains equality and gives equal rows. Therefore changing just the one-letter latent decomposition cannot improve the moment exponent. This is **not** a converse for general codebooks, block-correlated latent decompositions, or the actual optimal forecasting exponent.

[Independent shared-bank proof using translated lists](https://github.com/eliottcassidy2000/math/commit/7d8d6e2adc24f76b180727db88bd2d050d455525) and [independent weighted second-moment derivation](https://github.com/eliottcassidy2000/math/commit/eac81d477a11c4d4fdc141dc0b0a010050239ae6) reach the same upper exponent. [Ramanujan's prior stratum construction](https://github.com/eliottcassidy2000/math/commit/8b79793570f1307a580c235b1216efde47ee8bef) uses a relative pointwise envelope instead of this averaged second moment.
