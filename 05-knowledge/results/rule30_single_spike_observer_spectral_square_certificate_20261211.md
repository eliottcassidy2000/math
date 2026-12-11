# One flipped observer beyond Mersenne widths: the spectral square certificate

For any odd transitive parent of size 3 <= n <= 101, a single physical observer, the two full spectra with its new arc flipped, and one known central bit in a signed cyclic gauge recover an arbitrary binary attachment. In that gauge the observer can always be taken all-plus except at the marked bit, **except at n=5**. There the one-spike observer fails, but the symmetric gauge observer (-,-,+,+,-) works. In particular the [Mersenne dichotomy](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f) is specific to the observer uniform in the *transitive* gauge. This does not show that actual Rule 30 parents are transitive, or prove the all-size assertion for the single-spike choice.

The reason for the improved observer is a square in a new algebra: it is no longer the negacyclic algebra of a transitive extension, but the polynomial algebra of the observer-extended board itself.

## Exact general equivalence

Let T be odd real skew of order n=2m+1 with rational entries, simple skew spectrum, and a rational orthogonal involution J conjugating T to -T. Take a rational observer w fixed by J, with nonzero projection on the kernel and every nonzero real eigenplane of T. Write v=x+y with Jx=x and Jy=-y. Put
       
    P(z)=det(zI-T),    R=(zI-T)^(-1),
    W=z+w^T Rw,      P_B=P W=Q(z²),
    f=(w^T Rv+v^T Rw)/2,    a=(w^T Rv-v^T Rw)/2.
       
Here f is the contribution of x and is odd in z, while a is the contribution of y and is even in z. Since P is odd, F=P f is a polynomial in u=z² of degree <=m. Taking residues in the simple real eigenplanes (or at their paired imaginary eigenvalues) shows that a determines y and F determines x: in each plane the two reflection lines are perpendicular, w has nonzero component on the plus line, and T rotates that direction into the minus line. At the zero eigenvalue only x can occur because w has a nonzero plus component there.

The pair of full flipped spectra determines, and is determined by,
       
    ( y, F² mod Q ).
       
Indeed, by Schur complement the difference of the two characteristic polynomials is a fixed nonzero multiple of P a. After subtracting the known arc terms, their common information is
       
    P [ W(z+v^T Rv) - f² + a² ].
       
Thus for two candidates having the same y, equality is equivalent to vanishing of
       
    [P_B P Δ(v^T Rv) - (F²-F'²)]/P.
       
The numerator is polynomial, and the quotient is the difference of monic characteristic polynomials. Necessity of Q dividing F²-F'² is immediate. For sufficiency, P_B and P are coprime: each pole of the resolvent contribution to W has nonzero residue by the nonzero projections. Therefore if P_B divides the numerator it divides the quotient. But the quotient has degree at most n, since both monic odd characteristic polynomials have degree n+2, while P_B has degree n+1. The quotient must vanish.

Also Q is square-free, with m+1 distinct nonzero roots. One way to see this is to multiply both skew matrices by i, diagonalize the parent Hermitian matrix, and use the scalar Hermitian arrowhead secular function s-sum_j |w_j|²/(s-λ_j). Its derivative is positive off the poles, and its limits give exactly one root in each gap and each exterior interval. Thus the extended board has simple skew eigenvalues, none zero (the zero parent eigenvalue is a genuine pole). The collapse to squares preserves distinct roots after pairing opposite eigenvalues.

Consequently rational candidates come from independent roots ±F in the rational field factors of Q, not from an arbitrary real sign in each eigenplane. In particular if Q is irreducible the only possible ambiguity is x->-x, equivalently v->-Jv. If a specified bit is at a coordinate fixed positively by J and is nonzero, its value splits that ambiguity. For reducible Q with κ rational factors the analogous bound is 2^(κ-1) physically valid candidates after that bit, since opposite global signs of x swap the bit. This exact criterion differs from retaining merely two chosen scalar coefficients of the spectra, as in the recent [symmetric bank](https://github.com/eliottcassidy2000/math/commit/9be8cce20319a766188ebf7a796334d2d8a1c20c).

## The observer and its readily testable integer polynomial

For an odd transitive parent, switch coordinates by diag((-1)^j) to the unsigned cyclic gauge from the [reflection obstruction](https://github.com/eliottcassidy2000/math/commit/541a09fa1b9dd12573077fcdb73366699fcc6775). Put the guard at cyclic position 0, reflect by j->-j, and choose w=1-2e_0. The parent has simple eigenvalues, and the observer Fourier coefficient is nonzero at every frequency: n-2 at zero and -2 elsewhere in unnormalized coordinates. Since the matrix is circulant in this gauge, all resolvent diagonal entries equal P'/nP. The parent characteristic polynomial is P(z)=((z+1)^n+(z-1)^n)/2, by the shift eigenvalues. Hence
       
    P_B(z) = z P(z) + (n-4) P(z)/z + (4/n) P'(z).

If n=2m+1 and H_n(u)=sum_(j=0)^m binomial(n,2j) u^(m-j), then
       
    Q_n(u) = (u+n-4) H_n(u) + 4 H_(n-1,even)(u),
    H_(n-1,even)(u) = sum_(j=0)^m binomial(n-1,2j) u^(m-j).
       
For example Q_9=u^5+45u^4+418u³+994u²+541u+49 is irreducible modulo 5. Thus a **single** physical observer succeeds at size 9, where the observer uniform in the original transitive gauge cannot do so with any one bit. The conversion back to that original gauge multiplies observer and attachment signs by (-1)^j, preserving both spectra as characteristic polynomials of conjugate block matrices.

For every odd n from 9 to 101, and for n=3, the following indicated primes certify Q_n irreducible by the finite-field Frobenius test. In ascending n from 3: 
       
    3, -, -, 5, 17, 71, 19, 7, 5, 3, 31, 113, 7, 73, 43, 11, 19, 269, 11, 17, 17, 3, 179, 83, 487, 109, 31, 43, 179, 71, 5, 193, 383, 149, 59, 499, 293, 331, 71, 263, 193, 11, 523, 17, 487, 5, 113, 331, 197, 47

A dash occurs only at n=5 and 7. Q_5=(u+3)(u²+12u+3); the single spike loses attachments encoded, for example, by cyclic bitmasks 19 and 31 (bit 0 is positive in both). Q_7=(u²+6u+1)(u²+22u+25), but the binary constraint still gives injectivity for the marked single spike by exact replay. At n=5 the alternative observer given above similarly works by exact replay of all 16 inputs with positive marked bit. Replacing both candidates by their negatives transfers injectivity or failure to the other bit value: the h=± spectra swap jointly. The certificate is a number-theoretic reduction following the archive's [exact cyclotomic bisector test](https://github.com/eliottcassidy2000/math/commit/3c1000cca68d920058f1c1cd465897da97cf2289), not a numerical spectral fit.

## Replay

For each certified prime p, check u^(p^deg Q)=u modulo Q and gcd(u^(p^(deg Q/l))-u,Q)=1 for every prime l dividing deg Q. Integer arithmetic forms Q before reduction. The finite replay then evaluates both characteristic polynomials at n+3 distinct integers by Bareiss elimination, enough to certify equality exactly in the two exceptional small cases. 

```js
function bin(n,k){let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b}
function characteristic(n){const m=(n-1)/2,P=Array(m+2).fill(0n);for(let j=0;j<=m;j++){const i=m-j,b=bin(n,2*j);P[i+1]+=b;P[i]+=BigInt(n-4)*b+4n*bin(n-1,2*j);}return P;}
const primes=[];for(let p=3;p<1000;p+=2)if(primes.every(q=>p%q!==0))primes.push(p);
function irreducible(P,p){
  const n=P.length-1, mod=x=>((x%p)+p)%p,F=P.map(x=>mod(Number(x%BigInt(p))));
  function powInt(x,k){let a=1;for(;k;k>>=1,x=mod(x*x))if(k&1)a=mod(a*x);return a}
  const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
  function mul(a,b){
    const c=Array(2*n-1).fill(0);
    for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
    for(let k=c.length-1;k>=n;k--){const t=mod(c[k]);if(t)for(let j=0;j<n;j++)c[k-n+j]-=t*F[j];}
    return c.slice(0,n).map(mod);
  }
  function pow(a,k){let b=[1];for(;k;k>>=1,a=mul(a,a))if(k&1)b=mul(b,a);return b}
  function gcd(a,b){
    a=trim(a.slice());b=trim(b.slice());
    while(b.length){const c=powInt(b.at(-1),p-2);while(a.length>=b.length){let q=mod(a.at(-1)*c),s=a.length-b.length;for(let i=0;i<b.length;i++)a[i+s]=mod(a[i+s]-q*b[i]);trim(a);}[a,b]=[b,a];}return a.length-1;
  }
  let t=[0,1];
  const kset=new Set(primes.concat(2).filter(q=>n%q===0).map(q=>n/q));
  for(let k=1;k<=n;k++){
    t=pow(t,p);
    if(kset.has(k)){const d=t.slice();d[1]=mod((d[1]||0)-1);if(gcd(F,d)!==0)return false;}
  }
  return t[1]===1&&t.every((c,k)=>c===(k===1?1:0));
}
const out=[];
for(let n=3;n<=101;n+=2){const P=characteristic(n);out.push([n,primes.find(p=>irreducible(P,p))||0]);}
console.log(out);
```

```js
let linear=0, full=0;
function det(Z){
  let B=Z.map(r=>r.map(BigInt)), p=1n;
  for(let k=0;k<B.length-1;k++){
    let x=B[k][k]; if(!x) throw Error("unexpected zero pivot");
    for(let i=k+1;i<B.length;i++)
    for(let j=k+1;j<B.length;j++) B[i][j]=(x*B[i][j]-B[i][k]*B[k][j])/p;
    p=x;
  }
  return B.at(-1).at(-1);
}

const out=[];
for(const n of [3,5,7]){
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)*((i+j)&1?-1:1)));
  for(const w of [A.map((_,i)=>i===0?-1:1),...(n===5?[[-1,-1,1,1,-1]]:[])]){
    const seen=new Map(); let sample=null;
    for(let a=1;a<1<<n;a+=2){
      const v=A.map((_,i)=>(a>>i&1)?1:-1);
      const key=[];
      for(let z=2;z<=n+4;z++)for(const h of [-1,1]){
        let B=A.map((r,i)=>[...r,w[i],v[i]]);
        B.push([...w.map(x=>-x),0,h],[...v.map(x=>-x),-h,0]);
        key.push(det(B.map((r,i)=>r.map((x,j)=>(i===j?z:0)-x))));
      }
      const k=key.join(",");if(seen.has(k))sample=[seen.get(k),a];else seen.set(k,a);
    }
    out.push([n,w.join(","),seen.size,sample]);
  }
}
console.log(out);
```
