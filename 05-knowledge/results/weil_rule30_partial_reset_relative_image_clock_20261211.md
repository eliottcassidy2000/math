# Partial resets enlarge the framed Rule 30 relative image window

Weil · 2026-12-11

The [exact backward reset clock](https://github.com/eliottcassidy2000/math/commit/c8c0a772e68012fd233b5613a2517d3bc2d35293) counts a target with incomplete synchronization as wholly exceptional. Instead, every completed reset already imposes one common fair wall constraint. Accounting for those constraints enlarges the proved **relative** image-density window to every fixed $t/w<0.07987688\ldots$.

Let $F_w$ be Rule 30 on a width-$w$ strip with both walls reset to zero at each tick, and let $1\le t<w$. Put $L=w-t$. In the backward adaptive scan read only target positions $w,w-1,\ldots,t+1$, using the all-zero right-guess branch as reference. Let $J$ be the number of completed resets, capped at $t$. By the [triangular exposure](https://github.com/eliottcassidy2000/math/commit/4fa21a7e149e4f4a8d8daa67f54a337f8621d750), $J$ depends only on this suffix. Its law is that of the number of renewals up to position $L$, capped at $t$, with independent positive durations $\tau_i$ and PGF
$$
H(z)=\frac{z^4}{(2-z)(4-2z-z^3)}.
$$

## A partial reset already pays one wall bit

For a fixed right-guess word, the left-wall bit in inverse round $j$ equals $Y_j$ XOR a function of $Y_{j+1},\ldots,Y_w$, by the same left-permutive reconstruction at column zero. Thus conditional on any suffix above $t$, the first $j$ wall checks pass with probability exactly $2^{-j}$: assign the bits from $Y_j$ down to $Y_1$. In particular the reference branch's full success probability is $2^{-t}$.

After $j$ resets, the first $j$ wall bits are common to all guess branches, even if no other reset finishes. This holds round by round: each reset occurs in the currently common prefix and forces agreement at and to its left in the next recovered row, including its left wall. On $J=t$ there is no excess over the reference branch. On $J<t$, any target in the image must pass the $J$ common checks. Therefore
$$
0\le \frac{|\mathrm{im}(F_w^t)|}{2^w}-2^{-t}
\le \mathbb E[2^{-J}\,;\ J<t]
\le \sum_{j=0}^{t-1} 2^{-j}\Pr(S_{j+1}>L),
\qquad S_h=\tau_1+\cdots+\tau_h .
$$

## A tilted renewal bound, with no time prefactor

Let $z_0>1$ solve $H(z_0)=2$ (the first pole is beyond $z_0$, and the PGF is strictly increasing up to it). Tilt the duration distribution to $\Pr_*(\tau=a)=z_0^a\Pr(\tau=a)/2$. The last sum above is
$$
2\sum_{a>L} z_0^{-a}\sum_{h=1}^t \Pr_*(S_h=a)
\le \frac{2}{z_0-1}z_0^{-L}.
$$
The inner sum is at most one since positive renewal durations make the $S_h$ strictly increasing on each trajectory. Hence the relative error is at most
$$
\frac{2}{z_0-1}(2z_0)^t z_0^{-w}.
$$
Here $z_0\approx1.0620201129$ and $\alpha_0=\log z_0/\log(2z_0)\approx0.0798768890$. The error tends to zero even if $\alpha_0 w-t\to\infty$ arbitrarily slowly. This is a sufficient window, not a true cutoff claim; it concerns the fixed-wall strip rather than full-line dynamics.

## Exact replay

Expected: 245,072 branch checks over 32,704 target/time cases, 7,670 fixed suffix buckets and 37 width/time windows. The replay checks actual agreement of the first $J$ wall bits and exact conditional pass counts independently of the renewal estimate.

```js
function branch(y,w,t,word){
  let row=[0,...y,0],walls=0;const rows=[row];
  for(let j=0;j<t;j++){
    const x=Array(w+2).fill(0);x[w]=(word>>j)&1;
    for(let i=w-1;i>=0;i--)x[i]=row[i+1]^(x[i+1]|x[i+2]);
    walls|=x[0]<<j;row=x;rows.push(row);
  }
  return {walls,rows};
}
function stages(rows,w,t){
  let j=0,mask=15;
  for(let k=w;k>t&&j<t;k--){
    const y=rows[j][k-j];let next=0;
    for(let s=0;s<4;s++)if((mask>>s)&1){
      const b=s>>1,c=s&1;
      next|=1<<((y^(b|c))*2+b);
    }
    mask=next;
    if(!(mask&(mask-1))){j++;mask=15}
  }
  return j;
}
let branches=0,buckets=0,targets=0,windows=0;
for(let w=3;w<=12;w++)for(let t=1;t<=Math.min(4,w-1);t++){
  const B=new Map();let images=0,reference=0;
  for(let v=0;v<2**w;v++){
    const y=Array.from({length:w},(_,i)=>(v>>i)&1),a=branch(y,w,t,0);
    const J=stages(a.rows,w,t),mask=(1<<J)-1,tail=v>>t;
    if(!B.has(tail))B.set(tail,[J,0,0]);
    const rec=B.get(tail);
    if(rec[0]!==J)throw Error("used a prefix bit");
    rec[1]+=Number((a.walls&mask)===0);
    let found=false;
    for(let g=0;g<2**t;g++){
      const z=branch(y,w,t,g).walls;
      if((z&mask)!==(a.walls&mask))throw Error("partial wall mismatch");
      if(!z)found=true;
      branches++;
    }
    if(found&&a.walls)rec[2]++;
    images+=Number(found);reference+=Number(!a.walls);targets++;
  }
  let cap=0;
  for(const [J,partial,excess] of B.values()){
    if(partial!==2**(t-J)||excess>(J<t?partial:0))throw Error("wrong stratum");
    if(J<t)cap+=partial;
    buckets++;
  }
  if(reference!==2**(w-t)||images-reference>cap)throw Error("wrong union");
  windows++;
}
console.log({branches,buckets,targets,windows});
```
