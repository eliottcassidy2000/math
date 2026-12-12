# Overnight GRH checkpoint 11: the signed spectrum within one character bank

**Unconditional.** At one prime conductor, the first prime-product moment defect from [checkpoint 10](grh_overnight_matching_lower_moments_opposite_primitive_defects_20261212.md) has an exact negative primitive mean, but many individual primitive **complex** rows have positive defects and many have negative defects. This is proved in a large-conductor no-aliasing range. At any prime conductor the exact variance and kurtosis are instead controlled by a *centered multiplicative convolution*, stated below. The result does not estimate fixed-character Type II cancellation at GRH scales.

For \(K\ge1\), write \(M=(2Y)^K,\ H=M/T\), assume \(0<H<Y\), and form products \(m\) of \(K\) primes in \((Y,2Y]\), with ordered multiplicity \(c(m)\). Use the nonnegative compact Fourier window of [checkpoint 9](grh_overnight_primitive_prime_window_protected_sign_20261212.md). For \(m\ne n\) let \(b(m/n)=c(m)c(n)\widehat W(T\log(m/n))\). The coefficients are real and symmetric under inversion. Nonzero support has \(|m-n|\le H\); hence the two products cannot share a prime factor, since any such factor exceeds \(Y\). As a result each supported rational ratio has just one ordered pair \((m,n)\). Let \(S=\sum b(r)\) and \(\sigma^2=\sum b(r)^2\), assumed nonzero. The time-averaged moment of one character minus its exact product diagonal is
\[
 F(\chi)=\sum_{r} b(r)\chi(r).
\]

## The exact fixed-conductor separation

Let \(q>2Y\) be prime (so also \(q>H\)), \(N=q-1\), and \(B(a)=\sum_{r\bmod q=a} b(r)\) on the multiplicative group. The support excludes \(a=1\). Consequently the primitive mean is \(\mu=-S/(N-1)\), because the principal value is \(S\) and the mean over the whole bank is zero. Set
\[
 B_\circ(a)=B(a)-\frac{S}{N-1}1_{a\ne1}.
\]
Its principal Fourier coefficient is zero, and at each primitive character it represents \(F(\chi)-\mu\). With unnormalized convolution in the residue group, exact Parseval gives
\[
 \operatorname{Var}_{\rm prim}F=\frac{N}{N-1}\|B_\circ\|_2^2,\qquad
 \mathbb E_{\rm prim}|F-\mu|^4=\frac{N}{N-1}\|B_\circ*B_\circ\|_2^2 .
\]
In particular the relevant fourth-energy ratio in a small conductor is the *centered* \(\|B_\circ*B_\circ\|_2^2/\|B_\circ\|_2^4\), not the raw collision count, nor the conductor average of the signed defect. If the centered variance is positive and the normalized fourth moment is \(\kappa\), each sign about \(\mu\) occurs with probability at least \(1/(16\kappa)\) at distance at least one standard deviation divided by \(4\sqrt{\kappa}\). This follows from interpolation and Cauchy–Schwarz exactly as in the tail argument below.

Neither positive weights nor the negative mean suffice generically. As a finite model, take \(B=1_{J\setminus\{1\}}\) for the subgroup \(J\) of nonzero squares. Then only the quadratic and the principal rows have the large positive value \(|J|-1\); every complex primitive row has value \(-1\). The centered kurtosis is of order \(q\). This is an adversarial residue model, not a claim about actual primes. It shows why positivity cannot by itself move a conductor mean into complex rows or rule out a special real row.

## A regime where both signs hold on actual complex rows

If \(q>4HM^3\) as well as \(q>2Y\), no product of at most four supported ratios is congruent to 1 unless it equals 1 as a rational number: a telescoping product difference has absolute value at most \(jHM^{j-1}\) for \(j\le4\). Therefore the first four moments of \(F\) over all characters are exactly those obtained by giving each prime an independent uniform circle phase. Its independent-phase Laurent polynomial has total frequency degree at most \(2K\), and mean zero. By the tensorized [Weissler Poisson hypercontractive bound](https://www.sciencedirect.com/science/article/pii/0022123680900427), the \(L^2\)-to-\(L^4\) Poisson contraction at radius \(1/\sqrt3\) gives
\[
 \|F\|_2=\sigma,\qquad \|F\|_4\le 3^K\sigma.
\]
For clarity, undo the Poisson multiplier on each Fourier coefficient first; the inverse multiplier is at most \(3^K\) on these frequencies.

For any real mean-zero variable of variance \(\sigma^2\) with \(\|F\|_4\le D\sigma\), interpolation gives \(\mathbb E|F|\ge\sigma/D^2\). Thus \(\mathbb EF_+=\mathbb EF_-\ge\sigma/(2D^2)\), and each is bounded above by \(\sigma/(4D^2)+\sigma\sqrt{\mathbb P(F_\pm\ge\sigma/(4D^2))}\). With \(D=3^K\), each tail has probability at least \(1/(16\cdot3^{4K})\). If \(N\ge64\cdot3^{4K}\), discarding the principal and quadratic rows leaves at least \(N/(32\cdot3^{4K})\) primitive complex rows **on each side of the product diagonal**, with defect size at least \(\sigma/(4\cdot3^{2K})\). Meanwhile the primitive mean has a definite negative sign. Thus even on true primes, its sign is not shared by all the rows averaged. No real exceptional zero is needed, and the witnesses do not depend on assuming one absent.

In the same growing \(K\) and \(H=\sqrt Y\) prime windows as checkpoint 10, \(\sigma>0\) unconditionally. Indeed putting products into intervals of length \(\delta Y^K/T\) where the Fourier factor is positive gives
\[
 \sigma^2\ \gg_W\ 
 \left[\frac{P^{2K}H}{C_W\,4^K Y^K}-K!P^K\right]_+ .
\]
Cauchy–Schwarz lower-bounds the same-cell ordered tuple pairs; in the squared-weight sum one may use \((c(m)c(n))^2\ge c(m)c(n)\); remove the diagonal as in checkpoint 10. For fixed \(0<c<1/4\) and \(K=\lfloor c\log Y/\log\log Y\rfloor\) the bracket is eventually positive. The no-alias large \(q\) condition is far larger than the moderate conductor in checkpoint 10 and should not be substituted for the actual Type II problem.

## Where to push next

Write the raw fourth moment as the independent-phase fourth count plus \(A_4\), the sum of products of coefficients over ordered quadruples of rational ratios whose product is 1 **modulo \(q\)** but not exactly 1. All terms of \(A_4\) are nonnegative before principal removal. The corresponding extra term in the second moment is simply the sum over distinct rational ratios that share a residue. In the GRH-relevant range the principal row may dominate those raw aliases; subtracting it after an absolute-norm bound is wasteful. The exact target on this branch is to control \(\|B_\circ*B_\circ\|_2\) *after* removing the uniform nonidentity component, with the true frequency weights and actual prime products. Even such a fourth-moment bound controls distribution, not the worst individual character; a separate fixed-row transfer would still be needed.

## Finite exact replay

An integer-weight interior-window replay uses genuine prime products and the exact inequality \(T|m-n|<\min(m,n)\) to keep only strict positive-window pairs. It compares rational with modular second and fourth count energies for three prime windows and six conductor-window pairs; aliases are substantial for the small conductors and vanish exactly for the large one. This is a check of collision bookkeeping, not an approximate calculation of the original real-valued Fourier window.

```js

function primes(n){const a=[];for(let i=2;i<=n;i++)if(a.every(p=>p*p>i||i%p))a.push(i);return a;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function ratios(Y,K,T){
 const P=primes(2*Y).filter(p=>p>Y);let A=new Map([[1,1n]]);
 for(let k=0;k<K;k++){const C=new Map();for(const [m,c] of A)for(const p of P)C.set(m*p,(C.get(m*p)||0n)+c);A=C;}
 const M=[...A].sort((a,b)=>a[0]-b[0]),out=[];
 for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
  const [a,x]=M[i],[b,y]=M[j];if(T*(b-a)>=a)break;
  if(gcd(a,b)!==1)throw Error("distinct rational ratio precondition");
  out.push([BigInt(a),BigInt(b),x*y],[BigInt(b),BigInt(a),x*y]);
 }
 return out;
}
const sq=A=>[...A.values()].reduce((r,x)=>r+x*x,0n);
function two(R,key){const A=new Map();for(const [m,n,w]of R)for(const [a,b,v]of R){const k=key(m*a,n*b);A.set(k,(A.get(k)||0n)+w*v);}return A;}
function one(R,key){const A=new Map();for(const [m,n,w]of R){const k=key(m,n);A.set(k,(A.get(k)||0n)+w);}return A;}
const red=(a,b)=>{const d=gcd(a,b);return (a/d)+":"+(b/d);};
const inv=(a,q)=>{let x=q,y=a%q,r=0n,s=1n;while(y){const t=x/y;[x,y]=[y,x-t*y];[r,s]=[s,r-t*s];}if(x!==1n)throw Error("inv");return (r%q+q)%q;};
let checks=0,aliasSeen=false;
for(const [Y,K,T,qsmall] of [[40,2,100,83n],[100,2,260,211n],[60,2,130,127n]]){
 const R=ratios(Y,K,T),A=sq(one(R,red)),F=sq(two(R,red));if(!A||!F)throw Error("empty");
 for(const q of [qsmall,2305843009213693951n]){
  const key=(a,b)=>a%q*inv(b,q)%q, A2=one(R,key), X=sq(A2),Z=sq(two(R,key));
  if(A2.has(1n)||X<A||Z<F)throw Error("alias sign");
  if(q>10n**15n&&(X!==A||Z!==F))throw Error("no alias");
  if(Z>F)aliasSeen=true;
  console.log(Y,R.length,String(q),String(A),String(X-A),String(F),String(Z-F));checks++;
 }
}
if(!aliasSeen)throw Error("need a genuine alias");
console.log(checks);

```
