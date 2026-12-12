# Exact endpoint and bulk decomposition for biased Gilbreath pulses

**Proved.** Let X be independent marked bits on a length n=P+c zero-run, with P a power of two. Let Z be the surviving maximum-mark row after n−k binary difference steps. For k>c≥0 put r=k−c; choose a power s dividing P with max(c,r)≤s≤P, and q=P/s. Then an **invertible** binary read splits the *whole* row Z into c endpoint XORs and an r-bit bulk. Given the endpoint XORs, the bulk is a smaller Pascal read of s independent bits with explicit, generally unequal biases.

This refines [Shannon's fixed-offset extinction law](https://github.com/eliottcassidy2000/math/commit/dfda4a6aa96950b5d7319ddce5e4db0aa72b4541) when offsets and deficits grow together. It applies to the post-contraction binary mark model, not directly to prime half-gaps.

## 1. Exact conditioning by one short read

Write D=I+S as the rectangular binary difference operator. Since n−k=P−r,
```
W=D^(P−s) X,    Z=D^(s−r) W,    E=D^r Z=D^P X.
```
The carry-free factorization of P−s gives W_j=⊕_(l=0)^(q−1) X_(j+ls) for j=0,…,s+c−1. Thus E_j=X_j⊕X_(P+j) for j<c, consisting of independent paired-endpoint reads. Put U=the first r coordinates of Z. The map Z→(U,E) is invertible: D^r is monic in the shift, so each successive E coordinate reconstructs one more Z bit from the preceding r. Moreover U=D^(s−r) Y, where Y is the first s coordinates of W. This only uses initial W entries before s.

Let η_i=E (−1)^X_i. Conditional on E=e, the s lanes are independent (each uses disjoint original bits); their biases are
```
E((−1)^Y_j | E=e) =
  ∏_(0≤l<q) η_(j+ls)                                    if j≥c;
  [(η_j+(−1)^e_j η_(j+P))/(1+(−1)^e_j η_(j+P) η_j)]
       · ∏_(1≤l<q) η_(j+ls)                              if j<c .
```
Conditions with zero probability may be ignored. In a repeated lane, conditioning only couples the two endpoints; the displayed ratio is the bias of the left endpoint under its known pair parity. This proves a full distribution identity by a binary matrix inverse, not just a bound on rank or on the all-zero event.

## 2. Exact extinction formulas and a growing seam

In the identically biased model write η=1−2p and a=(1+η²)/2. At E=0 its probability is a^c. The first c compressed lane biases become η^q/a and the last s−c become η^q. Thus if τ is the first zero row and the extinction deficit is n−τ, then
```
Pr(n−τ ≥ c+r) = a^c · Pr[D^(s−r)Y=0],
```
with exactly those compressed independent biases. If r=s the last test reads all s lanes, and the closed product is
```
Pr(n−τ ≥ c+s) =
    a^c 2^(−s) (1+η^q)^(s−c) (1+η^q/a)^c.
```
If r<s, the fair reduced model has probability 2^(−r), since D^(s−r) has full output rank r. The ratio of the actual probability to a^c 2^(−r) lies between (1−b)^s and (1+b)^s, b=|η|^q/a, by comparing the independent product probabilities of each Y; the lower bound is merely trivial if b=1. In the ranges where q≥2 the conditional biases are nonnegative and the Walsh expansion gives the stronger lower bound 1 for the ratio.

At the top of the folded block r=s the relative threshold is sharp. For fixed 0<p<1, if c/s→β and s η^q→λ≥0 along q≥2, s→∞, the ratio to a^c 2^(−s) tends to
```
exp[λ(1−β+β/a)].
```
Below this scale, when s|η|^q→0, the fair reduced formula is uniformly relatively correct, including exponentially small probabilities. Above it the exact product exhibits accumulating bulk bias. The endpoint factor is not conflated with bulk bias: c can grow with s, including c=s, and lateral endpoint marks can carry nonidentical biases in the full law.

## Older cues

- [Fixed Pascal rank forcing](https://github.com/eliottcassidy2000/math/commit/a72818f5550ae84701d66133db8aa68bda86e551): read the exact digit operator rather than assume unrelated output rows. Here its monic recurrence supplies the inverse from (U,E).
- [Tetrahedral center pairs](https://github.com/eliottcassidy2000/math/commit/329177ec9db128df8fba8222bfc5c2fa0a983666): pair endpoints before taking a higher transform. Here the shared interior cancels in the XOR of the two folded reads.
- [Fano and Golay weight enumerators](https://github.com/eliottcassidy2000/math/commit/eaad1ba816c75d9b7e173a196e0fb7edc8f614e8): equal rank does not fix response to biased observations. Here full-rank reduced constraints still have a measurable multiplicative bias.

## Finite replay (JavaScript)

The replay compares the whole joint law of (U,E), with identical and unequal biases, against enumeration of the original independent bits.

```js
function bits(n,x){return Array.from({length:n},(_,i)=>(x>>i)&1);}
function get(a,t){a=a.slice();for(let s=0;s<t;s++){for(let i=0;i<a.length-1;i++)a[i]^=a[i+1];a.pop();}return a;}
const index=a=>a.reduce((s,v,i)=>s+(v<<i),0);
const probability=(x,p)=>x.reduce((s,v,i)=>s*(v?p[i]:1-p[i]),1);
let cases=0,cells=0;
for(const P of [2,4,8])for(let s=1;s<=P;s*=2)for(let c=0;c<=Math.min(3,s);c++)for(let r=1;r<=s;r++)for(let mode=0;mode<2;mode++){
 const n=P+c,eta=Array.from({length:n},(_,i)=>mode?(-1)**i*(.25+(i%4)*.1):.6);
 const p=eta.map(x=>(1-x)/2),q=P/s,M=Array(1<<(c+r)).fill(0),N=M.slice();
 for(let w=0;w<1<<n;w++){
  const x=bits(n,w),z=get(x,P-s+s-r),e=get(z,r);
  M[index(e)*2**r+index(z.slice(0,r))]+=probability(x,p);
 }
 for(let u=0;u<1<<c;u++){
  const e=bits(c,u),w=e.reduce((z,b,j)=>z*(1+(-1)**b*eta[j]*eta[j+P])/2,1),pY=[];
  for(let j=0;j<s;j++){
   let x=1;for(let l=0;l<q;l++)x*=eta[j+l*s];
   if(j<c){const b=(-1)**e[j];x=(eta[j]+b*eta[j+P])/(1+b*eta[j]*eta[j+P]);for(let l=1;l<q;l++)x*=eta[j+l*s];}
   pY.push((1-x)/2);
  }
  for(let y=0;y<1<<s;y++){const z=bits(s,y);N[u*2**r+index(get(z,s-r))]+=w*probability(z,pY);}
 }
 for(let i=0;i<M.length;i++){if(Math.abs(M[i]-N[i])>3e-13)throw Error([P,s,c,r,mode,i,M[i],N[i]]);cells++;}
 cases++;
}
return {cases,cells};
```
