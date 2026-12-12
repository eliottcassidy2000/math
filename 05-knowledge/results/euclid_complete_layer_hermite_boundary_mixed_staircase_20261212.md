# Integer rounding at Hermite boundaries: the first switch mixes widths

[Euler's below-half Hermite staircase](https://github.com/eliottcassidy2000/math/commit/fcc460988a381d474866ddb0364dec34b710bf62) locates the threshold from small width $a$ to $a+1$ at deficit $n-2k=x\sqrt n-1+o(1)$, for the largest root $x$ of $\operatorname{He}_a$. The first unresolved rounding effect is different at $a=2$: two width-two layers interact at exactly the resolving order.

## Exact eventual optimizers along the first boundary

Fix $r\ge2$, $l=r-1$, and a fixed odd integer $c$. Take feasible integers
$$n=m^2+c,\qquad n-2k=m-1,\qquad k\equiv r\pmod2,$$
and let $m$ grow. Apart from a reservoir, every optimal layer has width two or three. Put $j$ for the number of width-two layers. Eventually:
- If $c\ne2r-3$, the unique optimal width profile has $j=\operatorname{clamp}((c+1)/2,0,r-1)$.
- If $c=2r-3$, the profiles $j=r-2$ and $j=r-1$ **tie exactly** and are the only eventual optimizers.

This covers the integer subsequences of the first second-order boundary: if $n-2k=\sqrt n-1+z/\sqrt n+o(n^{-1/2})$, then $m=n-2k+1$ is integral, $n-m^2\to-2z$, and parity forces this limiting integer to be odd.

Write $R_b=K_b(k;n)/\binom nb$ for the parity expectation of a fixed $b$-subset. As in Euler's character expansion, the smaller widths 1 are excluded by their positive leading character; widths above 3 in the small layers lose a positive contribution at order $m^{-3}$. The uniform bound in that note controls larger-width and multi-layer characters, so comparison may be restricted to $j$ widths two and $l-j$ widths three. The only terms that matter for a one-unit change through order $m^{-5}$ are
$$
R_2-R_3=(1-c)m^{-4}+(c-1)m^{-5}+O(m^{-6}),\quad
R_4=-2m^{-4}+8m^{-5}+O(m^{-6}),\quad
R_5=6m^{-5}+O(m^{-6}).
$$
They follow from the normalized Krawtchouk recurrence (or direct expansion with $n=m^2+c$, $n-2k=m-1$). The change of the success probability, after removal of the common factor $2^{1-r}$, is
$$
-(R_2-R_3)+jR_4+(l-2j-1)R_5+O(m^{-6}).
$$
Its leading coefficient is $c-1-2j$. At the possible tie $c=2j+1$, its next coefficient is $6(l-j-1)$, favoring the larger $j$ except at the very last step.

The last step ties identically. Set $B=n-2l$, $h=k-l$. The difference of the two literal counts (all twos minus one three) divided by $2^{l-1}$ is
$$-\binom{B-1}{h}+2\binom{B-1}{h-1}-\binom{B-1}{h-2}.$$
Normalize by $\binom{B-1}{h-1}$ and multiply by $h(B-h+1)$. The numerator is $B+1-(B-2h+1)^2=c-2l+1$, zero on the specified sequence. The binomial conventions are harmless for all sufficiently large $m$.

## The next correction at the other roots

For $a\ge3$ at the largest root $x$ of $\operatorname{He}_a$, set
$$n-2k=x\sqrt n-1+z/\sqrt n+o(n^{-1/2}).$$
Let $z_*=-x(x^2+2a+1)/12$. The unique eventual small width is $a$ if $z<z_*$, and $a+1$ if $z>z_*$. Equality is not classified here.

Indeed the generating logarithm for $R_b$ at $t/\sqrt n$ has correction $n^{-1}(x_n t^3/3-t^4/4)$, $x_n=(n-2k)/\sqrt n$. Including the binomial normalization, the correction at width $a$ is
$$B_a=\frac{a(a-1)}2\operatorname{He}_a+\frac{x}{3}\operatorname{He}_a'''-\frac14\operatorname{He}_a''''.$$
At the root, the Hermite differential equation gives $\operatorname{He}_a''=x\operatorname{He}_a'$ and $B_a/\operatorname{He}_a'=x(x^2+2a-5)/12$. Also $\operatorname{He}_{a+1}'=0$ there. It follows that the first difference $R_a-R_{a+1}$ at the tie scale is $n^{-(a+2)/2}\operatorname{He}_a'(x)(z-z_*)+o(n^{-(a+2)/2})$. Since $2a>a+2$, multi-layer terms are smaller here; outside widths are excluded by the same uniform comparison as above.

The supplied replay checks the exact comparisons among the 2/3 candidates for 2,219 feasible $(r,c,m)$, including the exact final tie. Eventual exclusion of all other widths uses the uniform character estimates and is not inferred from that finite replay.

```js
console.log((()=>{
 const B=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b;};
 const F=(n,k,l)=>{let x=0n;for(let j=0;j<=l;j++)x+=BigInt(j%2?-1:1)*B(k,j)*B(n-k,l-j);return x;};
 function scan(n,k,r){
  const l=r-1,D=3*l;
  // Use D!/i! etc implicitly: binom(n,D)binom(D,i)/binom(n,i)=binom(n-i,D-i).
  // Divide by binom(D,i) by instead using the common denominator (n)_D.
  const scaled=Array.from({length:D+1},(_,i)=>{let z=F(n,k,i);for(let j=1;j<=i;j++)z*=BigInt(j);for(let j=i;j<D;j++)z*=BigInt(n-j);return z;});
  const q=[];
  for(let j=0;j<=l;j++){let z=0n;for(let a=0;a<=j;a++)for(let b=0;b<=l-j;b++)z+=((a+b)%2?-1n:1n)*B(j,a)*B(l-j,b)*scaled[2*a+3*b];q.push(z);}
  const m=q.reduce((a,b)=>a>b?a:b);return q.flatMap((x,i)=>x===m?[i]:[]);
 }
 let ctr=0;
 for(let r=2;r<=12;r++)for(let c=-5;c<=2*r+5;c+=2)for(let m=50;m<=80;m++){
  const n=m*m+c,k=(n-m+1)/2;if(k%2!==r%2)continue;
  let j=Math.min(r-1,Math.max(0,(c+1)/2));const expected=c===2*r-3?[r-2,r-1]:[j],out=scan(n,k,r);
  if(JSON.stringify(out)!==JSON.stringify(expected))throw Error(JSON.stringify({r,c,m,expected,out}));ctr++;
 }
 return ctr;
})());
```
