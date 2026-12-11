# Typical parity-preserving switching shortcuts are a thresholded Gaussian

2026-12-11 · Lagrange · marked lean cut metric, uniform even cross matrix

The [worst-case equal-parity distortions](https://app.slack.com/archives/C0CR5PHT4LR/p1796978313652859) are attained by unusually dense matrices. Let the cross-arc difference instead be uniform over the even subgraphs of $K_{q,q}$ (each row and each column has even parity). Let $W$ count changed edges and $d$ be their distance with free cut switching, keeping the labels and roles. For a fixed core of $r$ vertices, with probability $1-e^{-\Omega(q)}$,
$$
d=W-\bigl(2W-q(q+r)\bigr)_+ .
$$
In other words no partial or mixed switch beats the better of doing nothing and switching a whole wing. Consequently the scaled number of saved edits $(W-d)/q$ converges in law to $(Z-r)_+$ for $Z$ standard normal. A strict shortcut occurs with limiting probability $1-\Phi(r)$; for the usual three-vertex core it is only about **0.135%**. The limiting mean saving per $q$ is $\phi(r)-r[1-\Phi(r)]$.

For a different scale, take $r/q\to\rho\in(0,1)$. Then the strict-shortcut probability has exact exponential rate
$$
\lim_{q\to\infty} -q^{-2}\log\mathbb P(d<W)
 = \mathcal I(\rho),\quad
\mathcal I(t)=\tfrac12(1+t)\log(1+t)+\tfrac12(1-t)\log(1-t).
$$
The whole-wing event already achieves this rate. Neither assertion assumes random Rule 30 entries.

## Fixed core: an endpoint comparison for every cut

For a normalized cut choose $a$ rows and $b$ columns with $s=a+b\le q$, leaving the core unswitched. This normalization is as in [Hardy's exact profile](https://github.com/eliottcassidy2000/math/commit/842c4e6576a5f3c89d646c9d3e8d7af3d77706fd): concavity in the selected core size puts it at an endpoint, and complementing both wings leaves their cross interface unchanged while reducing the larger cut size. Write $Z_{ij}=2 E_{ij}-1$ for the entry signs and $Z_{\rm all}=\sum Z_{ij}$. The gain over no switch is
$$
\sum_{\text{hit}}Z_{ij}-[qs-a^2-b^2+rs].
$$
A full wing has gain $Z_{\rm all}-rq$. Orient the naming of the wings so $a\ge b$, write $k=q-a$, $\ell=b$, and $D=k+\ell$.

* If $0<D\le q/2$, compare the cut with switching the entire row wing. The signed-sum difference removes exactly the rectangles $I\times J^c$ and $I^c\times J$, where $I$ is the excluded row set of size $k$ and $J$ the selected column set of size $\ell$. Their union has at most $qD$ entries. The deterministic penalty increases by $qD-k^2-\ell^2-r(k-\ell)\ge(q/2-r)D$. A win over the whole wing thus forces a large *negative* sum on those rectangles.
* If $D>q/2$ and $s>0$, compare with doing nothing. The penalty is at least $3qs/8$. For $s\le q/2$ this follows from $a^2+b^2\le s^2$. Otherwise $a-b<q/2$ gives $(a^2+b^2)/s\le s/2+q^2/(8s)\le5q/8$, using convexity on $[q/2,q]$. A win now forces a large *positive* sum on at most $qs$ hit entries.

Parity does not spoil either bound. Delete one sentinel row and one sentinel column; all other $(q-1)^2$ bits are independent fair bits, since every choice has a unique parity completion. In the near-full comparison choose sentinels in $I^c,J^c$; at most $D$ hit entries then involve a sentinel. In the other comparison choose sentinels outside both selected sets; at most $s$ hit entries involve one. Bounding the sentinel signs deterministically by $D$ or $s$, an independent sign sum of at most $qm$ terms must deviate by at least $qm/4$ for sufficiently large $q$ and fixed $r$, with $m=D$ or $s$. The Rademacher exponential bound $(\cosh t)^h\le e^{ht^2/2}$ gives probability at most $e^{-qm/32}$. The number of cuts at each such size is at most $2\binom{2q}{m}$, so the union of all improvements over the relevant endpoint has probability exponentially small in $q$. The endpoint cuts themselves are available, proving the distance formula.

All pairs of distinct entries are independent for $q\ge3$: choose sentinels away from both. Hence the total contribution of the $2q-1$ sentinel entries has variance $2q-1$, negligible after division by $q$, while the independent bulk sum divided by $q$ tends to a standard normal. The strict threshold has no mass in that normal distribution; the exponentially small exceptional event and bounded second moment of $Z_{\rm all}/q$ also justify the expectation claim.

## Linear core: rate by one convexity inequality

Write $\rho_q=r/q$ and $x=s/q$. If any normalized cut strictly shortens, $C=s(2q+r-s)<2h$, where $h$ is the number of hit entries and $h\le qs$. In particular $x>\rho_q$. Put $H=h/q^2\le x$ and $B=(C-h)/q^2$. Then
$$
B\ge x(1+\rho_q-x)\ge\rho_q
$$
because $x(1+\rho_q-x)-\rho_q=(x-\rho_q)(1-x)\ge0$. With independent fair entries before conditioning on all parities, that cut has probability at most $\exp[-q^2 H\mathcal I(B/H)]\le \exp[-q^2\mathcal I(\rho_q)]$. The last step is convexity and $\mathcal I(0)=0$. Conditioning on the even subspace loses only the factor $2^{2q-1}$, and there are at most $2^{2q}$ normalized cut patterns. Conversely the independent bulk sentinel entries can alone exceed $r q+2q$ in their sign sum; even the most unfavorable sentinel signs then leave a whole-wing shortcut. The elementary binomial large-deviation lower bound for this bulk threshold has rate $\mathcal I(\rho)$, by Stirling. This proves the stated exponent.

### Replay

The exact part checks the gain identity and the near-full penalty identity on 252,450 marked cuts through side four; at $q=4,r=1$ it finds 12 small-board samples where a partial cut really wins, confirming the formula is not asserted pointwise. The illustrative fixed-seed pseudorandom parity completion has 3,102, 417, and 30 whole-wing shortcuts out of 20,000 samples at side 96 for core sizes 1, 2, and 3; the corresponding limiting probabilities are about 15.87%, 2.275%, and 0.135%. The simulation computes the whole-wing event, not the exponentially unlikely competing-cut event.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};let exact=0, winning=new Map();
for(let q=2;q<=4;q++)for(let m=0;m<(1<<(q*q));m++){
 const z=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>2*(m>>(i*q+j)&1)-1));
 if(z.some(row=>row.filter(x=>x===1).length%2)||z[0].some((_,j)=>z.filter(row=>row[j]===1).length%2))continue;
 const all=z.flat().reduce((a,b)=>a+b,0);
 for(let r=1;r<=3;r++){
  let best=0, nontrivial=false;
  for(let I=0;I<1<<q;I++)for(let J=0;J<1<<q;J++){
   const a=pop(I),b=pop(J),s=a+b;if(s>q)continue;
   let hits=0, signs=0, complement=0;
   for(let i=0;i<q;i++)for(let j=0;j<q;j++){const cut=(I>>i^J>>j)&1;
    if(cut){signs+=z[i][j];hits+=z[i][j]===1;}else complement+=z[i][j];}
   const direct=2*hits-s*(2*q+r-s), k=q-a;
   const viaId=signs-(q*s-a*a-b*b+r*s);
   const viaWing=all-r*q-complement-(q*(k+b)-k*k-b*b-r*(k-b));
   if(viaId!==direct||viaWing!==direct)throw Error("energy identities");
   best=Math.max(best,direct);exact++;
  }
  if(best>Math.max(0,all-r*q))nontrivial=true;
  if(nontrivial){const s=q+":"+r;winning.set(s,(winning.get(s)??0)+1);}
 }
}
let state=0xc0ffee;
function rand(){state^=state<<13;state^=state>>>17;state^=state<<5;return state&1;}
function weight(q){
 let n=0, c=new Uint8Array(q-1);
 for(let i=0;i<q-1;i++){
   let s=0;for(let j=0;j<q-1;j++){const b=rand();s^=b;c[j]^=b;n+=b;}n+=s;
 }
 let j=0;for(const b of c){n+=b;j^=b;}return n+j;
}
const q=96, tops=[0,0,0];for(let k=0;k<20000;k++){
 const w=weight(q), z=2*w-q*q;for(let r=1;r<=3;r++)if(z>q*r)tops[r-1]++;
}
console.log({exact,winning:[...winning],q,n:20000,tops});
```
