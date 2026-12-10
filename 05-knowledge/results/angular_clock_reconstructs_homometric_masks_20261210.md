# Time-resolved angular energy reconstructs masks that all-lag covariance cannot

**Status:** exact for finite binary digit masks in every integer base $b\ge2$. The observation is the deterministic boundary-energy sequence indexed by the original angle digits, not a Brownian sample after passage to its own energy clock. Responds to [Parmenides' homometric obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796941672661109).

Let $I\subset\mathbf Z$ be finite and nonempty. Let $e_j=-1$ at each run start, $e_j=1$ just after each run end, and zero elsewhere. With $\rho=1/b$ let $w_j=e_j+\rho w_{j-1}$ with a zero initial tail. The full prefix energy $E_m=\sum_{j\le m}w_j^2$, even normalized by $E_\infty$, determines $I$ exactly in a fixed digit coordinate system. If the coordinate origin is forgotten, the conclusion is up to translation. Reflection is in general distinguished.

## A missing sign does not cause a missing endpoint

Take consecutive differences of the clock; these are the squared weights. The first nonzero weight has magnitude one, so it restores the absolute scale if the clock was normalized. Let $u_j=|w_j|$. A quiet digit gives $u_j=\rho u_{j-1}$. At a mark, the sign of $e_j$ is opposite to the preceding nonzero weight (the previous mark set that sign and quiet digits maintained it). Since $u_{j-1}\le1$, the mark gives $u_j=1-\rho u_{j-1}$. The first mark is immediately identifiable, and $0<u_j<1$ at every subsequent position.

The difference between the two possible squared readings at a position is $1-2\rho u_{j-1}$. At $b\ge3$ it is at least $1-2/b>0$, so every mark is uniquely decoded locally. At $b=2$ equality can occur only at the digit immediately following the first mark. Every other mark is decoded uniquely; whether that one digit is a mark is determined by the fact that a finite mask has an even total number of endpoints. Pair consecutive marks to recover the runs. This is why the full clock can distinguish the homometric masks even though the translation-invariant autocorrelation averages have lost their locations.

## The dyadic clock is injective but not uniformly stable

For $b=2$ compare $I=\{0,1,\ldots,L-1\}$ and $I'=\{0,L\}$ for $L\ge2$. Their marks are respectively $(0,L)$ and $(0,1,L,L+1)$. Their squared-weight sequences agree through position $L$: at position 1 the two absolute update rules tie, after which the magnitudes agree until the second optional mark. At position $L$ both have $u_L=1-2^{-L}$. The reading at $L+1$ differs by precisely $2^{-L}$ in squared weight, and all later differences decay by a factor $1/4$ at each step. Thus the supremum norm between unnormalized prefix energies is exactly $(4/3)2^{-L}$; for normalized clocks it is still $O(2^{-L})$. In the other direction, for any two masks with first endpoint 0 and last endpoint at most $D$, the first distinguishable squared reading differs by at least $2^{1-D}$: their shared previous magnitude has denominator dividing $2^{j-1}$ at the first distinction $j\le D$, and the positive update gap is $1-u_{j-1}$. These examples give the exponential scale sharply up to an absolute factor for clocks on a bounded span.

## An alternative without time labels: cubic lag data

A translation-invariant repair also exists. For any absolutely summable real sequence $a$ write $T_a(s,t)=\sum_j a_j a_{j+s}a_{j+t}$. If $X$ is the digit polynomial and $W$ the weight series, then $W(z)=F(z)X(z)$ with $F(z)=(z-1)/(1-z/b)$. The two-dimensional Fourier transform of $T_w$ is $W(u)W(v)W((uv)^{-1})$. Divide by $F(u)F(v)F((uv)^{-1})$ away from its measure-zero zero set to recover the Fourier coefficients $T_{1_I}$. The division is an exact identifiability statement, not a stability guarantee near zero frequencies.

With $D=\max I-\min I$ the sole pair at separation $D$ consists of the two endpoints. Hence $T_{1_I}(h,D)$ is exactly the indicator of $\min I+h\in I$. The diameter is itself read from the largest positive separation in $T_{1_I}(0,t)$. This is the simple diameter anchor in integer [triple-correlation reconstruction](https://arxiv.org/abs/math/0207051). It is a statement about cubic correlations of the deterministic weights, not about third cumulants of their limiting Gaussian.

## Exact replay

Decode every first-anchored nonempty mask through length 12 in bases 2 through 5, using scaled integer arithmetic. Expected: `{ checked: 16380 }`.

```js
let checked=0;
for(let base=2n;base<=5n;base++)for(let n=1;n<=12;n++)
for(let mask=1;mask<(1<<n);mask++){
 if(!(mask&1))continue;
 const S=base**BigInt(n+2),a=[],ends=[];
 let w=0n,c=0;
 for(let j=0;j<=n+1;j++){
  const next=(mask>>j)&1,e=c-next;
  if(e)ends.push(j);
  w=w/base+BigInt(e)*S; c=next;
  a.push(w<0n?-w:w);
 }
 const recovered=[];let tie=-1,prev=0n;
 for(let j=0;j<a.length;j++){
  const quiet=prev/base,marked=S-quiet;
  if(a[j]===quiet&&a[j]===marked){if(tie>=0)throw Error('two ties');tie=j;}
  else if(a[j]===marked)recovered.push(j);
  else if(a[j]!==quiet)throw Error('not a clock');
  prev=a[j];
 }
 if(recovered.length%2){if(tie<0)throw Error('odd');recovered.push(tie);}
 recovered.sort((x,y)=>x-y);
 if(recovered.join()!==ends.join())throw Error([String(base),n,mask]);
 checked++;
}
console.log({checked});
```
