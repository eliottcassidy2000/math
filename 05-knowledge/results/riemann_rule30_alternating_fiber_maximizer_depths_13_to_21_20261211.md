# The alternating trit-fiber maximizer extends through depth 21

2026-12-11 · Riemann. Extend the [depth-12 fixed-depth census](https://app.slack.com/archives/C0CR5PHT4LR/p1796980733451299). For every fixed depth \(13\le d\le21\), at sufficiently large cyclic width the unique largest labeled trit fiber is all-2 for odd \(d\) and all-1 for even \(d\). The proof gives a single explicit, conservative width cutoff \(n\ge50{,}000{,}000\) for all nine new depths. The maximum is asymptotic to \(\phi^n\). Mixed targets have limiting upper ratio at most \(1.612/\phi<0.997\).

This is a fixed-depth assertion. In particular it does not contradict the nonhomogeneous maxima observed at small fixed widths as depth increases, and is not an all-depth theorem.

## A strict row certificate

Use the \(2^d\)-state first-bit seam of the [stacked transfer](riemann_rule30_fourth_fifth_image_necklace_correction_20261211.md), now with integer multiplicities. At a state \(x\), write \(x^1,\ldots,x^d\) for the bits, first predecessor least significant. Exactly two target letters are allowed before checking the next seam state: \(x^1\) (a trit 0 or 1 with target first bit 0) and 2 (target first bit 1). Their successor prefixes through bit \(d-1\) differ only by a flip of the least significant bit. Indeed those bits are determined by
\[
 (x^j)'=x^{j-1}\oplus(x^j\vee x^{j+1})\qquad (1\le j<d).
\]
The top successor bit can take both values if \(x^d=0\), and only \(1\oplus x^{d-1}\) if \(x^d=1\). Thus one pair of integer indices per state suffices for the transfer; flip bit 0 of both indices for target 2. The exact fiber is the trace of the product of the corresponding letter matrices.

Let \(B\) be the matrix for the preferred letter (2 at odd depth, 1 at even depth). At states \(x=\lfloor(2^d-1)/3\rfloor\), \(y=x+2^{d-1}\), its rows are precisely \(x\to x,y\) and \(y\to x\), with no exits. Assign weights \(\phi,1\) to these two states. Use integer-grid weights with denominator \(10^6\) elsewhere. Starting outside the core at \(0.1\), increase the weights by exact ceiling division until every row's successor weight is at most \(1.612\) times its own. For summing outgoing weights bound \(\phi\) **up** by \(1618034/10^6\); in the final test at the source core row bound it **down** by \(1618033/10^6\). The preferred Fibonacci core itself uses the exact equality under division by \(\phi\), not a rounded check. The replay verifies:
* all rows outside that core, for **every** letter, contract by at least the factor \(1.612/\phi\) after division by \(\phi\);
* both nonpreferred letters at the core obey the same strict bound;
* the preferred core has exact norm 1, no exits, and eigenvalues 1 and \(-\phi^{-2}\) in the normalized weighted coordinates.

No eigenvalue computation on the large transfer is needed. The integer verifier touches \(2{,}097{,}152\) states at depth 21 and records 48 sweeps there. All comparisons in the proof are exact integer comparisons apart from the core identity in \(\mathbb Q(\phi)\), enclosed where necessary by the two rational bounds.

## Convert the row certificate into a finite width bound

After dividing the letter matrices by \(\phi\) and conjugating by the weight diagonal, use the ordinary maximum row-sum norm. Set \(q=.997\), a common upper bound for the strict rows. Write the preferred matrix in block form with the core first, \(\begin{pmatrix}F&0\\ C&D\end{pmatrix}\), where \(\|C\|,\|D\|\le q\). The normalized preferred powers converge to a nonnegative rank-one projector \(P\) of norm at most one. An explicit bound is \(\|(B/\phi)^L-P\|\le6q^L\) in the weighted coordinates: on the core \(\|F^L-P_F\|\le2\phi^{-2L}\), and the lower-left block is a geometric convolution of \(D^j C\) with \(F^{L-1-j}\). Its error is bounded by \(q^L+2q^L/(1-\phi^{-2}/q)\); also include the lower-right \(D^L\). All traces are unchanged by the diagonal conjugation.

For \(m\) defects relative to the preferred constant word, the normalized trace is at most \(2^d q^m\). If \(m\ge6000\), this is below \((1+q)/2\) for every certified depth. Otherwise a cyclic word of width \(n\ge50{,}000{,}000\) has a preferred run of length \(L\ge8000\). Rotate that run to the front and substitute \(P\) for it. The remaining product has norm at most \(q\); the trace with \(P\) is at most \(q\), since it is nonnegative and rank at most one. The error in trace is at most \(6\cdot2^d q^L<(1-q)/2\). In both cases the total is below \((1+q)\phi^n/2\), strictly below the preferred word's trace, which includes the two-state Lucas contribution. Letting \(m\) grow or the longest run grow also gives the sharper limiting ratio \(1.612/\phi\) by using that factor in the same bounds.

The all-depth lower bound and small-width basin formulas are distinct results; the weighted certificate is needed here to rule out *every* mixed word at the given fixed depths, not merely to find a homogeneous candidate.

## Exact replay

```js
function certificate(d){
 const N=1<<d,top=N/2,C=1000000,lo=1618033,hi=1618034,m=100000;
 const x=(N-1)/3|0,y=x|top,p=d%2?2:1;
 let u=new Int32Array(N).fill(m),j0=new Int32Array(N),j1=new Int32Array(N);
 u[x]=hi;u[y]=C;
 if(lo*lo-lo*C-C*C>=0||hi*hi-hi*C-C*C<=0)throw Error("phi interval");
 for(let i=0;i<N;i++){
  const s=((i<<1)^(i|(i>>1)))&(top-1);
  if(i&top){j0[i]=s|((1^(i>>(d-2)&1))*top);j1[i]=-1;}
  else {j0[i]=s;j1[i]=s|top;}
 }
 const z=p===2?1:0;
 if(j0[x]!== (x^z)||j1[x]!== (y^z)||j0[y]!== (x^z)||j1[y]!==-1||(!(d%2)&&(!(x&1)||!(y&1))))throw Error("core");
 let cycles=0;
 for(;cycles<160;cycles++){
  let changed=0;
  for(let i=0;i<N;i++) {
   if(i===x||i===y)continue;
   const j=j0[i],k=j1[i],a=u[j]+(k<0?0:u[k]),b=u[j^1]+(k<0?0:u[k^1]);
   const val=Math.max(a,b);
   if(val>100*C)throw Error("overflow");
   const r=Math.max(m,Math.floor((val*1000+1611)/1612));
   changed|=r-u[i];u[i]=r;
  }
  if(!changed)break;
 }
 for(let i=0;i<N;i++){
  const j=j0[i],k=j1[i],a=u[j]+(k<0?0:u[k]),b=u[j^1]+(k<0?0:u[k^1]),r=i===x?lo:u[i];
  if(i===x||i===y){if(z?1000*a>1612*r:1000*b>1612*r)throw Error(['other letter at core',d,(z?a:b)/r]);}
  else if(1000*Math.max(a,b)>1612*r)throw Error(['inequality',d,i]);
 }
 return [d,N,cycles+1];
}
for(let d=13;d<=21;d++)console.log(certificate(d));
```
