# The first-comparison height has a quadratic-time exact solver

The [directed-run gluing recursion](https://github.com/eliottcassidy2000/math/blob/2eb1b1a48e99cb3fdcfc7f98eb09371eeaa59ae4/research/gilbreath-first-comparison-height-run-dynamic-program.md) reduces the [height problem](https://github.com/eliottcassidy2000/math/blob/b672b0efa90afe8693f788226d511cf34ea26142/research/gilbreath-pascal-packet-first-comparison-height-doubles.md) to cubic time. The ordered seam variable permits an exact additional reduction to **O(q²) arithmetic operations and O(q²) stored integers**, q=m+2, without ignoring any orientation.

At a shared source the recurrence already needs only the minimum over previous runs, independent of the new run endpoint. At a shared sink i, let h<i index the old run's start, let R_h be its optimal cost through i, and let e_h be its total incoming charge. For a new run of charge f the old part of the optimum is
    min_h (R_h−min(e_h,f)).
Since e_h strictly decreases with h, the indices e_h≥f form an initial segment through k. In that segment use prefix-min(R_h)−f; in the complementary segment use suffix-min(R_h−e_h). Either candidate is an exact admissible splice. For fixed i the new charge f increases with endpoint j. The cutoff k therefore only moves left, by at most i moves across all endpoints, giving the stated complexity. Computing run costs and charges still takes quadratic time. This does not assume a locally cheapest comparison is globally best.

At order 126 the exact endpoint minimum is **364182017303357394700854946026109416055**. Write the optimal sum of auxiliary vertex heights as U, M=max_j binom(m+1,j), and measure the normalized correction (U−2^m−q/2)/M. It is about 0.758353, 0.914598, 0.978999, 0.997850, 0.999967, 0.999999987 at the orders 14,30,62,126,254,510. The strictly alternating orientation has correction exactly 1−1/M: the even coefficients sum to 2^m, while the increases from taking the larger neighboring weight telescope to M−1. The solver quantifies how short of that orientation the optimum lies; convergence of the optimal correction to one is suggested, not proved here.

```js
const solve=m=>{
let q=m+2,a=[1n];
for(let j=1;j<q;j++)a.push(a.at(-1)*BigInt(q-j)/BigInt(j));
const E=[[],[]],C=[[],[]],D=[[],[]],min=(a,b)=>a===null?b:b===null?a:a<b?a:b;
for(let i=0;i<q;i++){
 for(let d of [0,1]){C[d].push([]);E[d].push([]);D[d].push([]);let e=0n,c=0n;for(let j=i+1;j<q;j++){const w=(d?a[j]:a[j-1])+1n;e+=w;c+=d?BigInt(j-i)*w:e;C[d][i][j]=c;E[d][i][j]=e;}}
 let src=null,pre=[],suf=[];
 for(let h=0;h<i;h++){src=min(src,D[1][h][i]);pre[h]=min(h?pre[h-1]:null,D[0][h][i]);}
 for(let h=i-1;h>=0;h--)suf[h]=min(h+1<i?suf[h+1]:null,D[0][h][i]-E[0][h][i]);
 let k=i-1;
 for(let j=i+1;j<q;j++){if(!i){D[0][i][j]=C[0][i][j];D[1][i][j]=C[1][i][j];continue;}
   D[0][i][j]=C[0][i][j]+src;
   let f=E[1][i][j];while(k>=0&&E[0][k][i]<f)k--;
   D[1][i][j]=C[1][i][j]+min(k>=0?pre[k]-f:null,k+1<i?suf[k+1]:null);
 }
}
let best=null;for(let h=0;h<q-1;h++)for(const d of [0,1])best=min(best,D[d][h][q-1]);let h=3n+2n**BigInt(m+1)+2n*BigInt(q)+2n*best;return {h,best,aMax:a[q>>1]};};
for(const [m,H] of [[2,"35"],[6,"319"],[14,"75347"],[30,"4844714283"],[62,"20240881492708846403"],[126,"364182017303357394700854946026109416055"]]){
 if(solve(m).h.toString()!==H)throw Error(m);
}
```
The scalar threshold is an exact [gluing test on a marked seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not an approximation based on smoothness or [an averaged clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md). This only optimizes the first gap-comparison layer over integers; deeper signs, apices and primality remain separate.
