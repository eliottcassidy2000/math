# A closed killed Markov kernel for consecutive unrestricted stars

The half-polynomial alone is [not Markov in unrestricted vertex growth](https://github.com/eliottcassidy2000/math/commit/eb6b8dbd9a7a27e69a8d522ec88df03de94fadd9), and even the marked polynomial pair can [lose the two-step law](https://github.com/eliottcassidy2000/math/commit/6abd2c2099e7216b17d00325d15fa66535d82e23). But a useful restricted process *is* Markov: keep growing by independent uniform stars and stop at the first core that lacks a completely uniform next half-polynomial. Its transition depends only on two consecutive polynomials.

Let A be an unrestricted core over F_q, q even, with half-polynomial P, ε=n mod 2, marked annihilator M=X^ε P, and r=ceil(n/2). Write U for the new half-polynomial. For every monic U of degree r,

    Pr(U and the new core is unrestricted | A)
      = q^(-r) ∏_(p | gcd(P,U)) (1−q^(-deg p)),

the product over distinct monic irreducibles. In particular the chance of another unrestricted core from A is exactly

    ∏_(p | P) (1−q^(-2 deg p)).

The conditional factors depend on which irreducibles are shared, not on their multiplicities or on hidden features of the old core. This is a closed form for the survival part of [Cauchy's general fixed-parent affine rank law](https://github.com/eliottcassidy2000/math/commit/b554c06880bb63b1d072aee168d2443f5aed75d8); it does not make the unrestricted growth process Markov after failure.

## Resolvent numerator for the next mark

Use R=(XI−A)^(-1), c=(1,…,1), and x for the new column. The one-star identity gives 1+xᵀRc=U/M. Symmetry and alternation give xᵀRx=X(xᵀRc)², as in the [one-star proof](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894). The Schur complement is therefore X(U/M)². Applying the bordered resolvent to (c,1) and multiplying by T=X^(1−ε)U gives the polynomial vector

    (Y, P),  where  Y=T Rc+P Rx.

The last coordinate is P because T M/(XU)=P. The new marked annihilator has the full allowed denominator T iff this numerator vector does not vanish mod any irreducible dividing T. That claim uses only the definition of a minimal denominator.

Factors of T not dividing P already pass by the last coordinate. One possible factor of T need not divide U: X at even old order. This factor also passes if it divides P but not U, since

    cᵀY = U+P  for ε=0, and  cᵀY=P  for ε=1.

Indeed cᵀRc=ε/X. All its positive-index moments vanish: odd ones by alternation, and the even moment at 2j is the square of the moment at j. It remains to impose one nonzero test at each p dividing both P and U.

## The common-factor tests are independent residue-field tests

For a fixed U the feasible columns form an affine space with direction K_c^⊥, where K_c is the span of c,Ac,… . This follows from the linear transfer xᵀRc of the one-star theorem. Moving by y in that orthogonal complement changes Y by P R y. Decompose into the old orthogonal primaries; at p the contributions of all other primaries vanish modulo p because P contains p. Thus the tests at different factors use independent uniform components of y.

For a common p, the identity (XI−A)Y=T c+P x puts Y mod p in ker(XI−A mod p). The possible shifts fill exactly the following line over the residue field:

* For nonzero p there is one chain of length 2e. In coefficient-field notation K_c in this primary is im N^e, which is also its own orthogonal complement. Its projection under the leading pole of p^e R is the full one-dimensional eigenspace modulo p. One can see this by splitting the primary over its coefficient field: p is a unit times X−λ at the chosen root, and the leading pole sends a generator of the half-chain to the bottom of that chain. The allowed target kernel is already this line.
* At p=X in odd old order a common factor means a zero chain of length 2s+1 with s≥1. Here K_c=im A^s in the zero primary, and its orthogonal complement is im A^(s+1) of length s. Again the leading pole gives the full one-dimensional kernel.
* At p=X in even old order the zero lengths are (2s+1,1), by the [physical classification](https://github.com/eliottcassidy2000/math/commit/b24a9766b8a5146e865e71cc2dff864916c6f29b). The zero-primary K_c has dimension s+1 and is self-orthogonal, hence equals its orthogonal complement there: its positive moments vanish and its characteristic vector has norm zero in the even-dimensional primary. For s≥1 the leading pole of X^(s+1)R maps this space onto the long-chain bottom line, since c has height s+1. The target kernel is two-dimensional, but cᵀY=0 reduces it to this same line. To see that, the long-chain bottom has norm zero, while the length-one block has a nonzero top self-moment and has a norm-one representative in the kernel after scaling. For s=0 the zero primary is a nonalternating two-space, and c^⊥ in that plane is itself the single shift line.

In each case Y mod p lies in the line onto which it is shifted uniformly. Its chance of being nonzero is precisely 1−q^(-deg p), proving the kernel.

## Averaging the kernel

For uniform monic U of degree r and squarefree d|rad(P), divisibility by d has probability q^(-deg d) because deg P≤r. Expand the product by inclusion-exclusion and average over U to get ∏_(p|P)(1−q^(-2 deg p)). A uniformly chosen unrestricted old core has uniform P of degree m=floor(n/2), so averaging once more gives

    Σ_(monic d, deg d≤m) μ(d) q^(-3 deg d) = 1−q^(-2)  (m≥1),

using the ordinary polynomial Möbius series 1−qt. Thus along the nested process, conditional on a uniform unrestricted core at order n≥2, the next core is unrestricted with probability exactly **1−q^(-2)**. This average is a two-time marginal; the survival times are not geometric. For example, start at even n=2m, m≥2, with a uniform unrestricted core. The three successive polynomial degrees are m,m,m+1. Integrating the first and third polys independently for a fixed middle U shows that the probability to survive two extensions is E[s(U)^2], where s(U)=∏_{p|U}(1−q^(-2 deg p)) and U is uniform monic of degree m. Since the mean is 1−q^(-2) and s(U) varies (take a pure power of one linear versus a polynomial with two distinct linear factors), this strictly exceeds (1−q^(-2))². One survival biases the surviving polynomials toward another survival.

## Limiting survival over longer runs

Start uniformly among unrestricted cores, and take the starting size to infinity with k fixed. The probability of surviving k extensions tends to
$$
  L_k=\prod_p (1-a,a) K_a^k \binom{1}{1},
  \qquad a=q^{-\deg p},\quad
  K_a=\begin{pmatrix}1-a&a\\1-a&a(1-a)\end{pmatrix}.
$$
Here rows and columns record absence/presence of p. For any fixed set of primes, the presence bits of independent uniform polynomials become independent Bernoulli(a) by reduction modulo the product of the primes. Integrating the killed kernel multiplies by an extra 1−a whenever two neighboring bits are both present. The omitted primes change the probability by at most k·Σ a³, summed over the omitted primes: both polynomials must be divisible by p, with probability at most a², and the loss factor is a. This summable bound proves the product limit.

Let ρ(a) be the Perron eigenvalue of K_a. The subsequent k→∞ limit of L_k^(1/k) is ∏_p ρ(q^(-deg p)), where

    ρ(a) = 1 − 2a³ / (1+a² + sqrt((1+a²)²−4a³)).

Indeed K_a has row sums 1 and 1−a², so the logarithm of each normalized factor is bounded in absolute value by −log(1−a²), summable over primes. This justifies interchanging the limit and the product. In binary the resulting rate is about **0.777215006**, rather than the one-step 3/4. This is an ordered double limit, not a claim for k growing at an arbitrary rate with n.

## Literal checks

Enumerate each unrestricted core and all its incident stars over F2 through six labels and F4 through four. The replay checks both the size of each polynomial fiber and the number of unrestricted stars within it. It uses the one-star formula with independently computed induced-deletion polynomials, and checks that spectral step directly by weighted matching parity through three old labels.

```js
function calc(q,n){
 const add=(a,b)=>a^b, mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&q)a^=(q===4?7:3);}return z;};
 const inv=a=>{for(let b=1;b<q;b++)if(mul(a,b)===1)return b;throw Error("inverse");};
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 function mark(A){const n=A.length;
  let v=Array(n).fill(1),B=[];
  for(let k=0;k<=n;k++){
   const w=v.slice();let p=n-1;
   for(;p>=0;p--)if(w[p]){
    if(!B[p]){const a=inv(w[p]);B[p]=w.map(z=>mul(z,a));break;}
    const a=w[p];for(let j=0;j<=p;j++)w[j]^=mul(a,B[p][j]);
   }
   if(p<0)return k;
   v=A.map(r=>r.reduce((s,x,j)=>s^mul(x,v[j]),0));
  }
 }
 function half(A){const n=A.length;
  const D=Array.from({length:1<<n},()=>new Uint8Array((n>>1)+1));D[0][0]=1;
  for(let U=1;U<D.length;U++){
   const b=U&-U,i=31-Math.clz32(b),S=U^b;
   D[U].set(D[S]);
   for(let T=S;T;T&=T-1){const y=T&-T,j=31-Math.clz32(y),a=A[i][j];if(!a)continue;
    for(let k=1;k<D[U].length;k++)D[U][k]^=mul(a,D[S^y][k-1]);
   }
  }
  return D.at(-1).join();
 }
 const degree=n>>1,k=Math.ceil(n/2),pols=[];
 function divides(P,F){
  const v=P.slice();for(let i=0;i+F.length<=v.length;i++){const a=v[i];if(a)for(let j=0;j<F.length;j++)v[i+j]^=mul(a,F[j]);}
  return v.every(x=>!x);
 }
 function monic(d,z){const L=Array(d+1).fill(0);L[0]=1;for(let i=d;i>0;i--){L[i]=z%q;z=Math.floor(z/q);}return L;}
 for(let d=1;d<=degree;d++)for(let z=0;z<q**d;z++){
  const f=monic(d,z);if(!pols.some(g=>2*(g.length-1)<=d&&divides(f,g)))pols.push(f);
 }
 let cores=0,stars=0;
 for(let g=0;g<q**E.length;g++){
  let x=g;const A=Array.from({length:n},()=>Array(n).fill(0));
  for(const [i,j] of E){A[i][j]=A[j][i]=x%q;x=Math.floor(x/q);}
  if(mark(A)!==k)continue;cores++;
  const P=half(A).split(",").map(Number), wanted=pols.filter(f=>divides(P,f));
  const counts=new Map(),T=A.map(a=>a.concat(0)).concat([Array(n+1).fill(0)]);
  const Q=Array.from({length:n},(_,i)=>half(A.filter((_,j)=>j!==i).map(r=>r.filter((_,j)=>j!==i))).split(",").map(Number));
  const start=P.concat(n%2?[0]:[]),off=start.length-Q[0].length;
  if(off!==1)throw Error("degree offset");
  for(let u=0;u<q**n;u++){
   let z=u;for(let j=0;j<n;j++){T[n][j]=T[j][n]=z%q;z=Math.floor(z/q);}
   const F=start.slice();for(let j=0;j<n;j++)if(T[n][j])for(let i=0;i<Q[j].length;i++)F[off+i]^=mul(T[n][j],Q[j][i]);
   const U=F.join();if(n<=3&&U!==half(T))throw Error("direct polynomial");
   const data=counts.get(U)||[0,0];
   data[0]++;if(mark(T)===Math.ceil((n+1)/2))data[1]++;
   counts.set(U,data);stars++;
  }
  if(counts.size!==q**k)throw Error("star support");
  for(const [z,[all,good]] of counts){
   const U=z.split(",").map(Number);let expect=q**(n-k);
   for(const f of wanted)if(divides(U,f))expect*=1-q**(1-f.length);
   if(all!==q**(n-k)||good!==expect)throw Error(JSON.stringify([q,n,P,z,all,good,expect]));
  }
 }
 return [q,n,cores,stars];
}
for(const [q,N] of [[2,6],[4,4]])for(let n=1;n<=N;n++)console.log(calc(q,n));
```
