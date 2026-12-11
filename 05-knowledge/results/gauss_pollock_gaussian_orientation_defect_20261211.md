# Exact size of the Gaussian Pollock orientation defect

December 11, 2026 · Gauss

Write Q_k for the positive integers represented by x²+ky². In the [Gaussian Pollock pair](gauss_pollock_exact_gaussian_double_bank_overlap_20261211.md), the actual common offsets are Q_4 ∩ Q_9; requiring the *same* square coordinate for the 2-test and the 3-test restricts to Q_36. The exact orientation defect is
```
#(((Q_4 ∩ Q_9) \\ Q_36) ∩ [1,Z])
   ~ (G/(2 Γ(1/4))) Z / (log Z)^(3/4),
G = lim_(s→1+) (s−1)^(1/4)
    · ∏_(p≡1 mod 12) (1−p^(−s))^(−1)
    · ∏_(p≡7,11 mod 12) (1−p^(−2s))^(−1) > 0.
```
So the common-coordinate form does recover the main overlap constant. The information it misses is of exact relative order (log Z)^(-1/4).

## Exact membership

An even common offset is divisible by 4, making both Gaussian coordinates even in every representation. Then Q_9 already implies Q_36. Likewise a common offset divisible by 3 has both coordinates divisible by 3 in every representation, so Q_4 implies Q_36. Only odd Gaussian norms coprime to 3 can fail, and common offsets there have n≡1 mod 3.

Normalize each odd Gaussian integer so the real coordinate is odd and the imaginary coordinate is even. This leaves only sign ambiguity and is preserved by multiplication. Reduce mod 3 and then divide out ±1, obtaining a class in C_4 = F_9^×/{±1}. Complex conjugation inverts the class and its parity says whether the norm is +1 or −1 mod 3. For norm 1 mod 3 the class is 0 or 2. Exactly class 0 permits the even coordinate to be divisible by 3, hence yields Q_36.

Unique factorization gives the possible classes for a prescribed n. An inert prime has an even exponent and contributes a rational scalar, hence class 0. A split prime p≡1 mod 12 has even class (0 or 2), independent of the choice of conjugate prime above p. Its sign is +1 if p belongs to Q_36 and −1 otherwise. A split p≡5 mod 12 has odd class. If even *one* such prime divides n, moving one factor from its Gaussian prime to the conjugate changes the class by 2. Both classes then occur, even if that rational prime's total exponent is even. In particular, 13 fails but 25 passes.

Thus the defect consists exactly of odd n coprime to 3 having no prime factor 5 mod 12, having even exponents at 7,11 mod 12, and having total sign −1 from the 1 mod 12 prime powers.

## Count

The unsigned multiplicative indicator has Euler product displayed above, with prime mean 1/4. The signed one uses the Q_36 sign at 1 mod 12. Its prime mean is 0. Indeed the Gaussian ray class group modulo (6) is C_4: the ring is a PID and
`(Z[i]/6)^× / image(Z[i]^×) ≅ F_9^×/{±1}`
by the same parity normalization (the unit group modulo 2 has size 2, interchanged by i). Chebotarev among Gaussian prime ideals gives equal counts in the two even classes. Degree-two primes do not affect the density, and each split rational prime with class 0 or 2 is counted twice in its respective class. Thus each of the two signs has rational prime density 1/8. These are Frobenian functions on rational primes: the ray class field is Galois over Q by conjugation invariance of (6), and the even classes are unchanged by conjugation.

Apply [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228#page=12) to the bounded multiplicative indicators. The unsigned sum has main coefficient G/Γ(1/4) and the signed sum is of smaller order (the mean-zero main coefficient vanishes). Subtract and divide by two. Equivalently the result counts orientation loss on aligned Pollock centers with a common offset cap. It does not give a second asymptotic term for all distinct Pollock targets: the off-center collision estimate used for the leading term need not be smaller than this defect.

## Exact replay

```js
const Z=1000000;
function marks(k){
  const t=new Uint8Array(Z+1);
  for(let y=0;k*y*y<=Z;y++)
    for(let x=0;x*x+k*y*y<=Z;x++)t[x*x+k*y*y]=1;
  return t;
}
const q=marks(4), r=marks(9), s=marks(36), sp=new Int32Array(Z+1), sign=new Int8Array(Z+1);
for(let p=2;p<=Z;p++)if(!sp[p])for(let n=p;n<=Z;n+=p)if(!sp[n])sp[n]=p;
let total=0,eligible=0;
for(let n=1;n<=Z;n++){
  let z=n, b=1;
  if(n%2===0 || n%3===0)b=0;
  while(b&&z>1){
    const p=sp[z]; let e=0; do{z/=p;e++}while(z%p===0);
    if(p%12===5||(p%12!==1&&e%2)){b=0;break;}
    if(p%12===1&&e%2){
      if(!sign[p]) sign[p]=s[p]?1:-1;
      b*=sign[p];
    }
  }
  eligible+=b!==0;
  const fail=Boolean(q[n]&&r[n]&&!s[n]);
  if(fail!==(b===-1))throw Error("orientation: "+n);
  total+=fail;
}
console.log([eligible,total]);
```

Output: `[27497,13718]`, the eligible and failing counts through one million. The script tests the exact multiplicative criterion against the three independently enumerated forms at every integer.
