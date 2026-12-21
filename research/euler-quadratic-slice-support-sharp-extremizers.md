# Every sharp quadratic support on the 14-of-28 slice comes from one triple

[The random-matching support bound](https://github.com/eliottcassidy2000/math/blob/5c5b9a37d5ac6b8a97d13c0d4b29a20ef01c49a0/research/hadamard-halfweight-fifteen-cubic-gauge-random-matching-proof.md) gives support fraction ≥2/9 for every nonzero complement-even real quadratic on the 14-of-28 slice. The bound is sharp, and equality holds precisely for nonzero scalar multiples of the indicator that three specified coordinates are all equal. This includes both all absent and all present, and is quadratic: on the three coordinates it is 1−(x+y+z)+(xy+xz+yz). Each of the two extreme patterns has probability (14·13·12)/(28·27·26)=1/9.

**Proof of uniqueness.** Denote by Z the event that the quadratic vanishes identically on the transversal cube of a uniform matching. Equality in the support bound requires Pr(Z)=1/9, since each other cube gives support at least 1/4. Partition the names into classes of interchangeable coordinates, as in the original proof. For any class size u≤14, use its bound with the listed threshold t(u). That bound is strict below 1/9 for every u except 3; the exact integer comparison is reproduced below. Therefore every class of size ≤14 is a triple.

For a three-class A, every matching has at least one crossing at its cut. The proof bounds E[K_A 1_Z] ≤ E[K_A]/25 = 1/9. Since Pr(Z)=1/9, a zero cube necessarily has exactly one crossing at A. Also every edge e across A's cut must have Pr(Z | e in the matching)=1/25: the upper bounds for these conditional probabilities sum to equality.

If two different triple classes A and B existed, fix an edge e between them. A zero matching containing e must pair the two leftover vertices of A together, and likewise the two leftover vertices of B. Conditioned on e, the probability of both prescribed pairs is 1/(25·23), less than the required 1/25. Thus there cannot be two triple classes.

The function is nonconstant at equality and hence has a class of size ≤14. There is exactly one such class, of size three. The other 25 coordinates are all interchangeable, since two classes of size >14 cannot coexist. The function depends just on the occupancy j of its triple. Complement-evenness groups j=0,3 and j=1,2. The first group has total probability 2/9 and the second 7/9, so equality requires the first group alone. This proves uniqueness.

The strictness test for the original cut bound:
```js
const t=[1,2,1,2,3,2,3,4,3,4,3,4,5,4];
function C(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
function df(n){let z=1n;for(;n>0;n-=2)z*=BigInt(n);return z;}
function fac(n){let z=1n;for(;n>0;n--)z*=BigInt(n);return z;}
const D=df(27);
for(let u=1;u<=14;u++){
  let tail=0n;
  for(let j=u%2;j<t[u-1];j+=2)
    tail+=C(u,j)*C(28-u,j)*fac(j)*df(u-j-1)*df(27-u-j);
  const K=BigInt(27*25*t[u-1]);
  const lhs=9n*(tail*K+D*BigInt(u*(28-u))), rhs=D*K;
  if(u===3 ? lhs!==rhs : lhs>=rhs)throw Error("cut "+u);
}
```

This is a sharp statement for the auxiliary real quadratic support lemma. It does not assert that such an extremizer is a pure quadratic derivative of a Boolean cubic.
