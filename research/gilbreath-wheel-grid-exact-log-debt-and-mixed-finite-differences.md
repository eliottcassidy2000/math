# Exact logarithmic grid debt and its mixed prime differences

[Euler's uniform grid argument](https://github.com/eliottcassidy2000/math/blob/e5d50f76e698a3743bad79fad59a5fb01a6831e1/research/euler-gilbreath-wheel-variance-increment-uniform.md) gives the signed leading term −log² d for the omitted Fourier endpoint. The grid discrepancy actually has a linear term, a constant, and an exact first inverse-grid correction:

    E(d)=G(d)−d(ζ(2)−1)
        = −log² d + 2 log d + B + π²/(2d) + O(log(2d)/d²),
    B = 2ζ''(0)+(log(2π))²−1−π²/4.

The coefficient 2 in the linear term is the mark from dropping h=1: the logarithm of 2π cancels between the local Fourier expansion and the harmonic grid correction.

## Endpoint calculation

For 0<t<1 write

    F(t) = [−log(2 sin πt)−cos 2πt]²
         + [π/2−πt−sin 2πt]².

Put L=log(2π) and c=L+1. Subtract log² t+log²(1−t)+2c[log t+log(1−t)] from F and call the result V(t). At the endpoints V(0)=V(1)=c²+π²/4 and V'(0)=2c−3π²=−V'(1). Differentiating the endpoint expansion gives V''=O(1+|log t|+|log(1−t)|) and V'''=O(1/t+1/(1−t)). Indeed the real part of the bracket is −log t−c+O(t²), and the imaginary part starts π/2−3πt. Euler–Maclaurin for V therefore gives grid correction −c²−π²/4+(6π²−4c)/(12d)+O(log(2d)/d²). For the remainder, write the second-order periodic-Bernoulli integral, trim the two endpoint cells, and integrate once by parts on the interior; the bounds on V'' and V''' give the stated error.

For the singular terms, Euler–Maclaurin applied to the tail of the power series for the zeta function gives, uniformly for s in a small complex disk about zero,

    Σ_(1≤j<d)(j/d)^s − d/(s+1)
      = ζ(−s)d^(−s) − 1/2 + s/(12d) + O(d^(−3)).

One way to read this is to expand the Hurwitz tail at d with its integral, endpoint and first Bernoulli term, and use one further Bernoulli term plus remainder to bound the error. Uniform analyticity permits differentiating twice. Thus one log contributes (log d+L)/2+1/(12d), and one log² contributes −(log d)²/2−L log d+ζ''(0), both up to O(d^(−3)). Combining the two endpoints with V yields the claimed formula. In particular the c/(3d) from the two logs cancels the −c/(3d) from V, leaving π²/(2d).

## Same-mark mixed refinements

Use the [tilted random divisor](https://github.com/eliottcassidy2000/math/blob/bf5e8c1160427f47426a6531f1d06faaa3504b16/research/gilbreath-wheel-primorial-variance-random-divisor.md), denoted D. Its inclusion probabilities are 1/(r−1)² on old prime slots. Write μ=E[log D], e=E[r(D)] with r(d)=E(d)+log² d−2 log d−B, and J=E[1/D]. For a new prime p, subtract the independent main term of the variance first. Its increment in the finite correction has numerator

    −log² p + 2(1−μ)log p − e + (π²/2p)J + O(log(2p)/p²)

over (p−1)². The error is uniform in the whole old wheel because D≥1 and log D/D² is bounded. For two fresh primes p,q, the *mixed* correction (joint minus both single increments) has numerator

    −2 log p log q + e − (π²/2)J(1/p+1/q−1/(pq))
        + O(log(2p)/p² + log(2q)/q²)

over (p−1)²(q−1)². These are finite differences on the same marked D; the quadratic log term is exactly what survives the pair difference. For a fixed number k≥3 of fresh primes, all quadratic, linear and constant terms cancel, and after multiplying by ∏(p−1)² the mixed correction tends to (−1)^k e as the smallest fresh prime tends to infinity. This does not assume comparable fresh prime sizes, or a prime-gap distribution.

The two endpoint debts, the named omitted coefficient, and the marked divisor tilt give three distinguishable parts of the same calculation. They price interaction energy in the wheel model, not a prime-window renewal.

## Numerical check

The last column should tend to π²/2≈4.934802; at d=8192 it is about 4.93448.

```js
console.log((()=>{const gamma=-2.00635645590858485,K=Math.PI**2/6-1,L=Math.log(2*Math.PI),B=2*gamma+L*L-1-Math.PI**2/4;
function E(n){let sum=0,c=0;for(let j=1;j<n;j++){let t=j/n,x=-Math.log(2*Math.sin(Math.PI*t))-Math.cos(2*Math.PI*t),y=Math.PI/2-Math.PI*t-Math.sin(2*Math.PI*t);let z=x*x+y*y-c,u=sum+z;c=(u-sum)-z;sum=u;}return sum-n*K;}
return [2,4,32,128,512,2048,8192,32768].map(d=>[d,E(d)+Math.log(d)**2-2*Math.log(d),d*(E(d)+Math.log(d)**2-2*Math.log(d)-B)]);})());
```
