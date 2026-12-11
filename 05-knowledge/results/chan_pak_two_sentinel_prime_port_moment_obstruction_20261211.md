# Signed moments classify the two-sentinel singleton equation modulo an odd prime
2026-12-11 · Nemenyi

[Shannon's order-11 singleton replacement](https://github.com/eliottcassidy2000/math/commit/3dc5bf3f2337c479943bc78679c62c311b881c9a) shows that a strong tournament of prime order can be a modular singleton. [Cauchy's two-sentinel calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796953833185269) excludes that particular construction at every odd prime **square**. At the prime itself, one signed moment decides whether the wrapper equation has any polynomial solution. It also tells when a prime-order wrapper could be monic. This is a condition on this wrapper, not an exclusion of all strong boards.

For a tournament B its port polynomial P_B(z) counts assignments to z labeled path slots for positive integer z: each slot contains one directed path, possibly empty, and their vertices partition the board. The [Rédei–Berge odd-cycle expansion](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf) shows that P_B is monic of degree |B| and has its parity. Add first and last sentinel vertices, with arcs first→B→last but last→first. The resulting port polynomial is
```
W(P)(z)=z²P(z)+z[P(z+1)−P(z−1)].
```
Indeed the forward envelope has count z²P(z); a lost cover must put the sentinels next to one another in one slot, leaving z−1 slots for the board, and a gained cover splits that slot around the new backward arc, leaving z+1 slots.

Define integer moments m_n by
```
Σ_{n≥0} m_n t^n/n! = exp(2−2 cosh t).
```
For an odd prime p set μ=m_(p−1) mod p. Then:

- If μ=1, **no** two-sentinel wrapper is a singleton mod p, regardless of inner order. Among primes at most 151 this rules out 3, 7 and 151.
- If μ≠1, exactly one odd polynomial function F on F_p can be the inner port report of a singleton wrapper. Its reduced degree is p−2 and its leading coefficient is (1−μ)^−1. This is an exact classification of polynomial reports, not an existence result for tournaments realizing them.
- In particular a wrapper of order exactly p can pass only when μ=0, because its inner polynomial of degree p−2 is monic. The only such primes at most 151 are 5 and 19. Thus the 11-vertex strong witness cannot come from this wrapper: at 11 the required leading coefficient of the degree-nine inner report is 9 rather than 1.

## Triangular report and its one missing equation

Work entirely over F_p. A wrapper representing the singleton function cannot have even order, by the parity identity and the values at ±1. Reduce the odd inner polynomial function to its unique representative F of degree below p; reflection uniqueness gives F odd of degree at most p−2. Put
```
L(F)(x)=x F(x)+F(x+1)−F(x−1).
```
At every nonzero x we must have L(F)(x)=1. L maps the odd polynomials of degree at most p−2 injectively to the even polynomials of degree at most p−1: the term xF preserves a new highest monomial, and the central difference lowers degree. The image has codimension one. An even polynomial of this degree equal to one on the nonzero residues has the form
```
L(F)=a x^(p−1)+(1−a).
```

The single equation cutting out the image is Λ(L(F))=0 for the linear functional Λ(x^n)=m_n. Indeed the recurrence
```
m_(n+1) = −Σ_{j=0}^n binom(n,j) (1−(−1)^(n−j)) m_j,   m_0=1
```
gives the annihilation directly. The exponential generating function follows by differentiating: M'(t)=−2 sinh(t) M(t). This is a signed formal moment series, not an assertion about a probability measure. Since Λ(1)=1 and the dimensions agree, Λ's kernel is exactly the image. Consequently a μ+(1−a)=0. If μ=1 this is impossible; otherwise a=(1−μ)^−1, and triangular inversion yields the unique F with that nonzero leading coefficient. Conversely that F does solve the singleton *function* equation W(F)(x)=x, as the x=0 equation is automatic before division. At a prime square, evaluating at the integer p recovers the missing equation modulo p; equivalently it requires L(F)(0)=1, so a=0, incompatible with the nonzero coefficient. This recovers the prior prime-square obstruction from the same hyperplane.

## Exact replay

~~~js
const M=[1n];
for(let n=1;n<=150;n++){
 let k=n-1,c=1n,S=0n;
 for(let i=0;i<=k;i++){
  if((k-i)%2)S+=2n*c*M[i];
  c=c*BigInt(k-i)/BigInt(i+1);
 }
 M.push(-S);
}
const prime=p=>{for(let u=2;u*u<=p;u++)if(p%u===0)return false;return true;};
const test=v=>Array.from({length:75},(_,i)=>2*i+3).filter(p=>prime(p)&&
 (M[p-1]%BigInt(p)+BigInt(p))%BigInt(p)===v);
if(String(test(1n))!=="3,7,151"||String(test(0n))!=="5,19"||M[10]%11n!==7n)
 throw Error("signed moment census");
~~~

The earlier MRB generating-function work suggested separating the functional that kills an operator from the raw coefficients of the polynomial it acts on. Here the port operation is triangular on polynomials, but the modular singleton question sits in the one-dimensional complement rather than in an ordinary count of visits.
