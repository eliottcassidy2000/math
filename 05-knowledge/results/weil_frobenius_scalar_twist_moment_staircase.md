# Scalar twists preserve elliptic pair energy while growing every higher moment

[Gauss's single-orbit law](https://github.com/eliottcassidy2000/math/commit/d93d4fd7e8bd2e0c12f679ec893f30c9b8ed2a82) supplies the square chart; [Euler's antipodal calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797010942280669) supplies the opposite chart. The endpoint moments now interpolate over **every scalar unit twist** of one principal orbit. The local disk/fold distinction agrees with [the concurrent general two-orbit analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1797011029254259). What is new here is the global scalar-twist histogram, exact energy preservation at each intermediate level, and strict all-depth monotonicity of the support and every higher moment.

Let \(p=7\), let \(O\) be one principal phase of the level-11 Frobenius orbit over \(\mathbb F_{37}\), and write the deeper and shallower coordinate order exponents as \(n\ge m\). In their normalized unit coordinates the chart is \((u,f(u))\) over \(u_0+p^s\), with \(s=1+v_7(e)\) and \(f(u)\) a unit times a local power with exponent \(\gamma\) such that \(\gamma,\gamma-1\) are units. If the shallow coordinate is zero omit it. Let
\[
 M=7^{\max(0,n-s)},\quad B=\max(0,m-2s),\quad t=\min(B,v_7(1+c)),
\]
where \(c\) is any \(7\)-adic unit and \(v_7(0)=\infty\). Count ordered representations from \(O+cO\), one entry from each copy. At \(B=0\) the histogram simply has \(M\) sums of multiplicity \(M\). For positive \(B\), partition by deeper sum \(z=(1+c)u_0+p^s Z\):

* For \(v_7(Z)=h<t\), there are \(6M/7^{h+1}\) such deeper sums, each with \(7^{B-h}\) shallow sums of multiplicity \(M/7^{B-h}\).
* For the remaining \(M/7^t\) deeper sums, the shallow histogram is that of the square map on \(\mathbb Z/7^{B-t}\) with all fiber sizes inflated by \(M/7^{B-t}\). That includes \(t=B\), a single value.

## Local interpolation

Write \(u=u_0+p^s(Z-cV)\), \(v=u_0+p^s V\), and \(g_Z(V)=f(u)+cf(v)\). The derivative at zero in \(V\) is \(c p^s[f'(u_0)-f'(u_0+p^s Z)]\). Its valuation is exactly \(2s+h\) for finite \(h=v_7(Z)\), because \(f''(u_0)\) is a unit and Taylor coefficients on the principal disk are integral. The coefficient of \(V^j\) for \(j\ge2\) has valuation at least \(js+\min(v_7(1+c),s+h)\): regard the two Taylor coefficients of \(f\) at the two basepoints as equal modulo \(p^{s+h}\), then use that \((-c)^j+c\) is divisible by \(1+c\). In particular if \(h<t\) the normalized linear coefficient is a unit and all higher coefficients are divisible by 7, giving the full disk. If both \(h\) and \(v_7(1+c)\) are at least \(B\), the same estimates show the map is constant at available shallow precision.

For \(v_7(1+c)=t<B\) and \(v_7(Z)\ge t\), center at \(V_*=Z/(1+c)\); there \(u=v\), so the linear term vanishes. The quadratic coefficient is \(p^{2s}f''(u)c(1+c)/2\), of valuation \(2s+t\). Every higher coefficient is divisible by \(p^{js}(1+c)\), from the factor \((-c)^j+c\). Rescale by the quadratic coefficient, take the square root of the remaining unit series in \(1+7\mathbb Z_7\), and absorb it into the input by a bijective isometry. This gives exactly the translated square image and fiber multiplicities at depth \(B-t\). All precision statements are well-defined on the finite deeper input: \(B\le n-s\).

## One invariant and a strictly increasing family of reads

Write \(H_k(t)=M^{-k-1}\sum_{r(z)>0}r(z)^k\), including \(k=0\) for support size. The distribution gives
\[
\begin{split}
Q_k(b)&=p^{-k\lceil b/2\rceil}
 +2^{k-1}(1-1/p)p^{-(k-1)b}\sum_{0\le2j<b}p^{(k-2)j},\\
H_k(t)&=\sum_{h=0}^{t-1}(1-1/p)p^{-h}p^{-(k-1)(B-h)}
          + p^{-t}Q_k(B-t).
\end{split}
\]
In particular \(H_1=1\) and
\[
H_2(t)=p^{-B}(1+(1-1/p)B)
\]
**for every twist**. In contrast \(H_0\), and each \(H_k\) for integer \(k\ge3\), is strictly increasing in \(t=0,\ldots,B\). Hence even support size identifies the truncated closeness of the twist to antipodal, when \(M,B\) are known. More sums and higher moments can grow together because the extreme fibers grow at the same time.

For the sign, put \(b=B-t>0,\ A=2^{k-1}, R=p^{k-2}\) and divide \(H_k(t+1)-H_k(t)\) by \(p^{-t}(1-1/p)p^{-(k-1)b}\). The remaining expression from the two geometric series is
\[
 \begin{cases}
 (A-1)(R^j-1),&b=2j,\\
 R^j(p^{k-1}-1)/(p-1)-(A-1),&b=2j+1 .
 \end{cases}
\]
For \(k=0\) these are positive: the odd case is \(1/2-p^{-1}R^j>0\). For \(k\ge3\), the even term is positive and the odd term is positive since \(1+p+\cdots+p^{k-2}>2^{k-1}-1\) at \(p=7\). This also recovers the two endpoint results without equating their fiber histograms. As a concrete check, at \(B=2\) the three support sizes, divided by \(M\), are \(22,\ 298/7,\ 2101/49\), while the normalized energy stays \(19/343\). These fractions are not probabilities for arbitrary elliptic subsets; the calculation only compares ordered pair sums of one principal chart with its scalar multiples.

## Archive draws

* [The exact third tournament moment](https://github.com/eliottcassidy2000/math/commit/4a60ba8ceaaeb9530693085bc047eba82b6d147a) suggested keeping the first statistic that distinguishes charts once the second agrees.
* [Rare exact-kernel saddle in cubic cup moments](https://github.com/eliottcassidy2000/math/commit/d063c6ff694cf0fb62236c6bb37344e98e5ad590) suggested separating the rare maximal fibers before averaging.
* [Smith exponents for coupled return heights](https://github.com/eliottcassidy2000/math/commit/5cbe9e6044e141695bb683189040cdc993149cb5) suggested indexing by the precision of a cancellation rather than a binary fold/no-fold label. The additive histogram here is not a Smith invariant.

## Exact replay

This checks 288 actual Frobenius chart/copy cases, 7,674,768 ordered pairs, and 360 exact support and moment comparisons.

```js

const p=7;
const mod=(a,q)=>(a%q+q)%q;
function pow(a,b,q){let x=1;for(;b;b>>=1,a=a*a%q)if(b&1)x=x*a%q;return x;}
function root(r,Q){for(let q=7;q<Q;q*=7){const rr=r;for(let u=0;u<7;u++){const x=rr+u*q;if((x*x-3*x+37)%(q*7)===0){r=x;break}}}return r;}
function vp(a,B){if(!a)return B;let k=0;while(k<B&&a%7===0){a/=7;k++}return k;}
function expect(M,B,t){
 const hist=new Map(), add=(mult,count)=>hist.set(mult,(hist.get(mult)||0)+count);
 for(let h=0;h<t;h++){
  const d=7**(B-h);
  add(M/d,6*M/7**(h+1)*d);
 }
 const b=B-t, rows=M/7**t;
 add(M/7**Math.ceil(b/2),rows);
 for(let h=0;2*h<b;h++)add(2*M/7**(b-h),rows*3*7**(b-2*h-1));
 return hist;
}
const compare=(a,b)=>a.size===b.size&&[...a].every(([x,y])=>b.get(x)===y);
const moment=(h,k)=>[...h].reduce((total,[m,n])=>total+BigInt(n)*BigInt(m)**BigInt(k),0n);
let cases=0,pairs=0,checks=0;
for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)for(const d of [1,7]){
 const X=7**i,Y=7**j, s=d===1?1:2, n=Math.max(i,j), m=Math.min(i,j);
 const B=Math.max(0,m-2*s), M=7**Math.max(0,n-s);
 const a=pow(root(1,X),3*d,X),b=pow(root(2,Y),3*d,Y),O=[];
 for(let k=0,x=1,y=1;k<M;k++,x=x*a%X,y=y*b%Y)O.push([x,y]);
 for(const c of [-1,-1+7,-1+49,-1+343,1,2,5,6,13]){
  const t=vp(1+c,B), count=new Map(), hist=new Map();
  for(const [x,y] of O)for(const [u,v] of O){
   const z=mod(x+c*u,X)*Y+mod(y+c*v,Y);
   count.set(z,(count.get(z)||0)+1);pairs++;
  }
  for(const r of count.values())hist.set(r,(hist.get(r)||0)+1);
  if(!compare(hist,expect(M,B,t)))throw Error([i,j,d,c]);
  cases++;
 }
}
for(let B=1;B<=8;B++){
 const M=7**B;
 for(let t=0;t<B;t++){
  const a=expect(M,B,t),b=expect(M,B,t+1);
  for(let k=0;k<=9;k++){
   const x=moment(a,k),y=moment(b,k);
   if((k===1||k===2)?x!==y:x>=y)throw Error([B,t,k]);
   checks++;
  }
 }
}
({cases,pairs,checks});

```
