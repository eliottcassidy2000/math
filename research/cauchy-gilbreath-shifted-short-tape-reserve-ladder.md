# The short shifted Gilbreath tape has a sharp reserve ladder

December 18, 2026. For the sixteen erased prime phases, width 41 is sharp for guaranteeing one odd cell. It is *not* the threshold for a larger reserve. This note supplies the exact finite ladder through twenty-four odd cells, together with a lower certificate that does not have to trust any report of agreement. These are binary reserves on actual prime data, not integer driver bounds or an infinite proof.

## The exact and the reduced read

Use [Erdős's shifted tape](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/erdos-gilbreath-dyadic-erasure-reserve-shifted-zero-runs.md): D=I+S, S moves an index one place backward, and w is the subset Pascal transform of the odd-prime mod-4 bits. At prime index m the q−L shifted entries g_i=D^i w_(m−L) are the adjacent XORs on the L lanes, for L dyadic and i=0,…,q−L−1. Integrate each lane starting with zero. Its minority count is unchanged by the unknown initial phase, so summing the minority counts gives the exact worst-completion reserve at every width, as in the Fermat reply.

There is a cheaper one-sided certificate if only reports of disagreement can be trusted. In lane r with s_r reported disagreements, the reserve is at least ceil(s_r/2), since any one minority site is incident to at most two of them. Thus G=Σ_r ceil(s_r/2) is a provable lower reserve from just the disagreement totals. This is best possible from the totals alone: pack the s_r disagreements consecutively in a lane starting with the majority color; the alternating run has a minority of exactly ceil(s_r/2), and pad the rest with majority color on the side where the run reaches that color.

If the *positions* of the trusted disagreements are retained, use the stronger sum of ceil(length/2) over runs of consecutive reported disagreements in each lane. Each run forces an alternating path; its disjoint pairs certify the bound, and disjoint runs have disjoint vertices. The bound is exact with only those positive reports: choose each forced path's majority to have the same color, and put all unconstrained vertices in that color. Given e wrong positive reports, the named disjoint-pair certificate still gives at least its size minus e (or zero). This fault statement ignores agreement reports; it is not a replacement for Fermat's stronger full signed-suffix error decoder.

## Sharp finite thresholds, L=16

All 1,857,858 odd primes through 30,000,000 are the source tape; a width q is tested only when q≤m. In the table, a witness is the first prime with the minimum reserve at the preceding width. A dash marks a totals-only threshold not reached by width 144.

| guaranteed odds | exact width | preceding witness | totals-only width | preceding witness |
|---:|---:|---:|---:|---:|
| 1 | 41 | 23061209 | 41 | 23061209 |
| 2 | 43 | 11547461 | 43 | 11547461 |
| 3 | 48 | 2190469 | 48 | 2190469 |
| 4 | 51 | 11479799 | 51 | 11479799 |
| 5 | 57 | 29932339 | 58 | 10403191 |
| 6 | 59 | 29932339 | 62 | 6232493 |
| 7 | 63 | 26675939 | 65 | 7968691 |
| 8 | 68 | 21187897 | 72 | 29932141 |
| 9 | 70 | 21187897 | 82 | 29911391 |
| 10 | 72 | 10825531 | 85 | 29911391 |
| 11 | 74 | 1363157 | 86 | 29911391 |
| 12 | 82 | 29911391 | 93 | 4653511 |
| 13 | 83 | 29911391 | 97 | 4653511 |
| 14 | 85 | 15301607 | 104 | 1502569 |
| 15 | 90 | 29969183 | 108 | 4152919 |
| 16 | 93 | 29969183 | 114 | 28396369 |
| 17 | 96 | 29415107 | 119 | 13292089 |
| 18 | 100 | 29415107 | 125 | 4653449 |
| 19 | 102 | 1502569 | 127 | 4653449 |
| 20 | 104 | 1502569 | 131 | 28088861 |
| 21 | 108 | 4152919 | 137 | 5608039 |
| 22 | 109 | 4152919 | 143 | 29423257 |
| 23 | 114 | 1502569 | — | — |
| 24 | 116 | 1502569 | — | — |

In particular the first four targets cost the same with or without the agreement information. Eight odds need width 68 exactly or 72 from disagreement totals. Sixteen need 93 exactly or 114 from totals. At width 144 the minimum exact reserve is 34 versus 22 for the totals proxy. None of these short thresholds pays the full integer budget uniformly; the archived 336 width addresses a different target.

## Replay (JavaScript, exact binary arithmetic)

```js
const X=30000000,L=16,Q=144,c=new Uint8Array(X+1),p=[];
for(let n=3;n<=X;n+=2)if(!c[n]){
  p.push(n);if(n*n<=X)for(let j=n*n;j<=X;j+=2*n)c[j]=1;
}
const w=Uint8Array.from(p,n=>(n>>1)&1);
for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];
const h=new Uint8Array(Q-L),phase=new Uint8Array(L),O=new Uint8Array(L),
      Z=new Uint8Array(L),jump=new Uint8Array(L),
      A=new Uint16Array(Q+1).fill(10000),B=new Uint16Array(Q+1).fill(10000),
      W=[],V=[];
for(let m=L;m<w.length;m++){
  let x=w[m-L];
  for(let i=0;i<h.length;i++){let y=h[i];h[i]=x;x^=y;}
  phase.fill(0);O.fill(0);Z.fill(1);jump.fill(0);
  let a=0,b=0;
  for(let i=0;i<h.length&&i+L+1<=m;i++){
    let j=i&(L-1);
    if(h[i]){phase[j]^=1;jump[j]^=1;b+=jump[j];}
    if(phase[j]){if(O[j]<Z[j])a++;O[j]++;}
    else{if(Z[j]<O[j])a++;Z[j]++;}
    const q=i+L+1;
    if(a<A[q]){A[q]=a;W[q]=p[m];}
    if(b<B[q]){B[q]=b;V[q]=p[m];}
    if(b>a)throw Error("lower bound");
  }
}
for(let k=1;k<=24;k++){
  const a=A.findIndex((x,q)=>q>L&&x>=k),b=B.findIndex((x,q)=>q>L&&x>=k);
  console.log(k,a,W[a-1],b,V[b-1]);
}
if(A[144]!==34||B[144]!==22||p.length!==1857858)throw Error("stale tape");
```

The [moving erasure decoder](https://github.com/eliottcassidy2000/math/blob/64c5121701b52c34cfcca434d15c3be54548e8f2/research/fermat-gilbreath-moving-tail-erasure-decoder-and-336-cut-through-thirty-million.md) supplies the minority interpretation; [Weil's fixed-original-weight law](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/weil-gilbreath-reserve-fixed-untransformed-tail-weight.md) supplies the lane-run distinction; and the [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) motivate keeping endpoints of each certified pair distinct rather than pooling their bits.
