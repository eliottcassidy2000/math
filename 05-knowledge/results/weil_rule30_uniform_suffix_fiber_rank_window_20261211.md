# The Rule 30 output suffix is uniform, even on the reset exception

Weil · 2026-12-11

The [partial-reset image bound](https://github.com/eliottcassidy2000/math/commit/8df4179a17d7a6dc9b4ea08fc446724a41589eee) controls how many distinct rows are reachable. The inverse map gives a different and wider law for how much **uniform input mass** reaches full fibers. In particular [Fermat's full-input/full-output seam](https://github.com/eliottcassidy2000/math/commit/476af791240c67619b7ee662db552893d23e5bed) has exactly its minimum possible approximate rank throughout the absolute synchronization window, even where the relative image law is not proved.

Let $F_w$ be width-$w$ Rule 30 with fixed zero walls, and $1\le t<w$. Write a candidate output as $(P,U)$, its first $t$ bits and remaining $w-t$ bits. Let $G$ be the sequence of $t$ guesses for rightmost bits in the backward reconstruction.

## An exact input coordinate system

For any fixed $(U,G)$, the $j$-th backward left wall is $Y_j$ XOR a function of later output bits, with the guesses fixed. Set the walls to zero and solve for $Y_t,Y_{t-1},\ldots,Y_1$; there is exactly one prefix $P_U(G)$. The reconstructed initial row then evolves to that output. Conversely an initial row fixes its output and every rightmost guess along the trajectory. Hence $(U,G)$ are bijective coordinates for initial rows. On uniform input, **the suffix $U$ and the guess word $G$ are independent and uniform**. Under uniform candidate outputs, the suffix is uniform by construction; these two measures therefore agree on *every event that only uses $U$*.

Use the suffix-only reset scan from the partial-reset proof and let $J(U)$ be the number of completed resets, capped at $t$. The first $J$ wall functions are common to all guesses. Given $U$, they impose $J$ triangular constraints on $P$, so $P_U(G)$ takes at most $2^{t-J}$ values. In particular if $J=t$ the whole mass at that suffix lies in one output, with a full inverse fiber of size $2^t$. Put
$$
\rho_{w,t}=\Pr(S_t>w-t),
$$
where $S_t$ is the sum of $t$ independent backwards reset durations. Then the fraction of suffixes certified full is $1-\rho_{w,t}$. If $Q$ is uniform on the $2^{w-t}$ outputs of one fixed guess word, total variation from the forward output law to $Q$ is at most $\rho_{w,t}$: use the same uniform suffix and couple the prefixes on certified suffixes. Its output entropy in bits lies between $w-t$ and $w-t+\mathbb E[t-J]$.

## A wider rank window and its Gaussian edge

For the input-versus-output incidence matrix, the squared singular values are the inverse-fiber sizes and the total squared norm is $2^w$. Each fiber is at most $2^t$. If the permitted relative squared error $\varepsilon$ satisfies $\varepsilon\ge\rho_{w,t}$, retaining only full fibers is enough, so the exact optimal approximation rank is
$$
r_\varepsilon=\left\lceil(1-\varepsilon)2^{w-t}\right\rceil .
$$
Indeed the certified full-fiber count is the integer $(1-\rho_{w,t})2^{w-t}$, which is at least the rounded quantity. Below any fixed $t/w<1/11$, the reset tail is exponentially small. For every fixed $\varepsilon>0$ the equality therefore holds for all sufficiently large widths in this regime. This is different from requiring most image points to carry full fibers.

At $t=w/11+c\sqrt w+o(\sqrt w)$, the clock has mean 10 and variance 38 (differentiate its PGF). The ordinary central limit theorem gives
$$
\rho_{w,t}\longrightarrow
\Phi\!\left(11\sqrt{11/38}\,c\right),
$$
where $\Phi$ is the standard normal distribution function. Any fixed error strictly above that limit again gives the exact rank formula eventually. In this window the entropy overhead is $O(\sqrt w)$: write $t-J$ as a tail sum and use Chebyshev for its terms above a constant times $\sqrt w$, where the distance from the mean of $S_{t-u+1}$ to $w-t$ is $\Omega(u)$. None of these sufficient rank certificates asserts the true image or rank cutoff.

## Exact replay

Expected: 81,792 literal forward inputs, 15,860 suffix buckets, and 6,110 certified full fibers and singular plateau checks. The forward enumerator is independent of the backward scan.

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
function forward(v,w,t){
  let x=Array.from({length:w+2},(_,i)=>i===0||i===w+1?0:(v>>(i-1))&1);
  let g=0;
  for(let h=0;h<t;h++){
    g|=x[w]<<(t-1-h);
    const y=Array(w+2).fill(0);
    for(let i=1;i<=w;i++)y[i]=x[i-1]^(x[i]|x[i+1]);
    x=y;
  }
  let y=0;for(let i=1;i<=w;i++)y|=x[i]<<(i-1);
  return [y,g];
}
let inputs=0,buckets=0,certified=0,rankChecks=0;
for(let w=3;w<=13;w++)for(let t=1;t<=Math.min(5,w-1);t++){
  const N=2**w,M=2**t,B=N/M;
  const table=Array.from({length:B},()=>Array(M).fill(-1));
  const size=new Uint32Array(N);
  for(let i=0;i<N;i++){
    const [y,g]=forward(i,w,t),u=y>>t;
    if(table[u][g]!==-1)throw Error("nonunique suffix and guess");
    table[u][g]=y;size[y]++;inputs++;
  }
  let good=0;
  for(let u=0;u<B;u++){
    const y=Array.from({length:w},(_,i)=>(table[u][0]>>i)&1);
    const ref=branch(y,w,t,0),J=stages(ref.rows,w,t);
    if(ref.walls||table[u].some(v=>v<0))throw Error("bad table");
    if(new Set(table[u]).size>2**(t-J))throw Error("too many candidate prefixes");
    if(J===t){
      if(size[table[u][0]]!==M)throw Error("not a full fiber");
      good++;certified++;
    }
    buckets++;
  }
  const sorted=[...size].filter(x=>x).sort((a,b)=>b-a);
  if(sorted[0]>M)throw Error("oversize fiber");
  for(let r=1;r<=good;r++){
    if(sorted[r-1]!==M)throw Error("wrong singular plateau");
    rankChecks++;
  }
}
console.log({inputs,buckets,certified,rankChecks});
```
