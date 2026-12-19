# A coefficient-height obstruction to fixed-rung Fermat certificates

Let F_n=2^(2^n)+1. The conjecture that only F_0 through F_4
are prime is still open. The goal here is to test a particular
index-dependent compositeness-certificate format, not to
claim any new Fermat number is composite.

Fix a nonnegative lag ℓ and put X=F_n−1 and D=2^ℓ, so
F_(n+ℓ)=X^D+1. Suppose an integer polynomial P of degree d≥1
and height H=max |coefficient of P| gives a proper certificate
`1<|P(X)|<F_(n+ℓ), P(X) divides F_(n+ℓ)`.
Then

```
H ≥ X^min(d/D,1) / (2(d+1)).
```

The polynomial may change arbitrarily with n; only the lag
in the consequence below is fixed. In particular no
bounded-degree certificate with positive degree and log-height
o(2^n) works at arbitrarily late rungs at any fixed lag. This
rules out polynomial-in-n coefficients and, more generally,
coefficients of singly exponential size in n. It extends the
[fixed-prime wheel limitation](https://github.com/eliottcassidy2000/each-problem/blob/main/fermat-primes/README.md)
to growing coefficients in one exact prior-rung carrier.

## Proof

Put Φ(T)=T^D+1. This polynomial is irreducible over Q:
Φ(T+1) is Eisenstein at 2 (for D a power of 2 every
intermediate binomial coefficient is even). If P and Φ shared
a factor over Q, monic division by Φ would give P=ΦQ with
Q integral; then the nonzero multiple P(X) could not be proper.
Thus the integer resultant R=Res(Φ,P) is nonzero.

An integral Bézout identity from the Sylvester matrix gives
R=A(T)Φ(T)+B(T)P(T) for integer polynomials A,B, up to sign.
Evaluating at the rung shows |P(X)| divides R. Every root ζ
of Φ has |ζ|=1, so
```
|P(X)| ≤ |R| = product_(Φ(ζ)=0) |P(ζ)| ≤ ((d+1)H)^D.
```
If H<(X−1)/2, the leading term dominates:
```
|P(X)| ≥ X^d − H(1+X+⋯+X^(d−1)) > X^d/2.
```
Combining proves the displayed bound in that case. Otherwise
H≥(X−1)/2≥X/4 for X≥2, which directly implies the same bound.

Constant polynomials are deliberately excluded: the resultant
has no power of X with d=0. Conversely, the obstruction is not
just a statement that a fixed prime hits one rung. For n+ℓ≥2,
any odd prime q dividing F_(n+ℓ) must have
q≡1 mod 2^(n+ℓ+2). Indeed 2 has multiplicative order
2^(n+ℓ+1) modulo q, so q≡1 mod 8. The supplementary quadratic
character of 2 and Euler's criterion put that order in (q−1)/2.
Thus constant certificates of polynomial size in n also end
after finitely many rungs. Large constant certificates, moving
lags, and unrelated compositeness witnesses are not excluded.

The proof uses the same marked-resultant mechanism as the
[fixed-offset endpoint note](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/01-canon/theorems/THM-3148-fixed-offset-frobenius-endpoint-resultant-classification.md),
but the active bound here comes from unit-circle conjugates,
not from the local behavior of a Frobenius clock. In particular
the [mask criterion](https://github.com/eliottcassidy2000/math/blob/23125ed3abb30f9644a208ffd4a3d35a437ce344/research/mrb-prime-radical-tournament-mask-fermat-criterion.md)
does not supply the missing index-dependent invariant.

## An independent finite control, without extracting factors

[Pépin's test](https://zaguan.unizar.es/record/46574/files/texto_completo.pdf?version=1)
at n≥1 tests whether 3^((F_n−1)/2) is −1 mod F_n. For a prime
F_n it follows from Euler's criterion and F_n≡5 mod 12.
Conversely, if that congruence holds, the order of 3 at
every prime divisor must be 2^(2^n), so every prime divisor
is at least F_n. The only possible such divisor is F_n
itself. F_0=3 needs no test. This replay confirms the five
known primes and compositeness from n=5 to n=12 inclusive;
these finite statuses are classical. The remaining target is
an argument that works for every late n, not a faster phase
readout or a reproof that early rungs are composite.

```js
for(let n=1;n<=12;n++){
 const e=2**n,F=(1n<<BigInt(e))+1n;
 let z=3n;
 for(let j=0;j<e-1;j++)z=z*z%F;
 if((z===F-1n)!==(n<=4))throw Error("Pepin status");
 console.log(n,z===F-1n,z.toString(16).slice(-16));
}
```
