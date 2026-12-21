# The finite exception-patch frontier: cap 70 at depth six

This is an exact extension of [Heraclitus's cap-63 localization](https://github.com/eliottcassidy2000/math/blob/b59d27e72086fd028016b99688692dcdcb709420/research/heraclitus-gilbreath-localize-exceptional-prime-gap-cones.md), a valid repair for the [retracted deep-mark drop](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md). It does not use the invalid claim that one deep mark controls every strict seed in its window.

Let B be the target cap. Every depth-d cell whose dependency interval avoids exceptional top gaps (>B) is automatically ≤B. For each exceptional index i, a single exact patch [i−d,i+d] supplies every possibly affected depth-d cell. Merge the patches when they touch or overlap. In each intervening region, verify a prime chain whose jumps are at most 2B; every omitted genuine prime gap in that region is then ≤B. Known patch endpoint ranks and genuine exact consecutive gaps inside the patches are required. A prime witness alone does not establish its rank.

On the first 1,048,576 half-gaps from 3 to 16,290,089, the first depth at which the row maximum is ≤B gives the following finite tradeoff:
```
B   first d  exceptional raw slots  distinct exact gaps in patches
70       6                      11                           143
68      10                      21                           441
65      12                      40                         1,000
64      13                      42                         1,134
63      15                      46                         1,426
62      16                      65                         2,145
60      20                      79                         3,239
57      25                     127                         6,448
55      35                     186                        13,157
52      39                     300                        23,429
50      42                     406                        33,879
```

The cap-70 point costs 143 exact half-gaps and 127,436 ordinary-region jumps, before accounting for which segment endpoints are already trusted. These are distinct types of observations, not a single reading budget. For the ordinary regions farthest-reach greedy gives the fewest jumps given the chosen boundaries. The depth is the first that works on the actual tape for that B; no claim is made that these patches are the best possible certificate or recur on larger prime ranges.

## Exact replay

```js
const M=16290089,N=1048576,s=new Uint8Array(M+1),P=[];
for(let q=3;q*q<=M;q+=2)if(!s[q])for(let t=q*q;t<=M;t+=2*q)s[t]=1;
for(let q=3;q<=M;q+=2)if(!s[q])P.push(q);
if(P.length!==N+1 || P.at(-1)!==M)throw Error("index");
const a=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
for(const B of [70,68,65,64,63,62,60,57,55,52,50]){
  const ix=[];for(let i=0;i<N;i++)if(a[i]>B)ix.push(i);
  const x=a.slice();let d=0,hi=a.reduce((m,x)=>Math.max(m,x),0);
  while(hi>B&&d<80){
    hi=0;for(let i=0;i<N-d-1;i++){
      const v=Math.abs(x[i+1]-x[i]);x[i]=v;hi=Math.max(hi,v);
    }d++;
  }
  if(hi>B)throw Error("depth");
  const patch=[];
  for(const i of ix){
    const l=Math.max(0,i-d),r=Math.min(N,i+d+1);
    if(patch.length&&l<=patch.at(-1)[1])patch.at(-1)[1]=Math.max(r,patch.at(-1)[1]);
    else patch.push([l,r]);
  }
  let sum=0,jumps=0,prev=0;
  for(const [l,r] of [...patch,[N,N]]){
    let i=prev;
    while(i<l){
      let j=i+1;if(P[j]-P[i]>2*B)throw Error("missing exception");
      while(j<l&&P[j+1]-P[i]<=2*B)j++;
      i=j;jumps++;
    }
    sum+=r-l;prev=r;
  }
  console.log({B,d,exceptions:ix.length,patchReads:sum,jumps});
}
```

Connections worth using: [the sharp protected shell](gauss-gilbreath-protected-upper-cap-shell.md) requires checking the whole relevant cone; [the variable-cap prime cover](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md) supplies the sparse outside certificate; and [the zero-tail seam](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md) says how to use a later genuinely binary row. Cap 70 is not a binary reset.

## Two-stage screening: 72 exact gaps and two extra bits for cap 70

Neményi's [local triple rule](https://github.com/eliottcassidy2000/math/blob/86553a1cad1ba242fd6f717338b4cfd380df7306/research/nemenyi-gilbreath-deep-mark-dyadic-obstruction-and-patch-frontier.md) is valid in precisely the short window needed here. If one input of a triple is u, its depth-two value is ≤max(u,77−u). For the middle input this follows by bounding both first differences; for an exterior input use the reverse triangle inequality ||x−y|−|z−y||≤|x−z|. Thus a named 1 in the bit of weight 16 or 32, under cap 77, makes any containing triple safe for every B≥63.

First certify that the high raw gaps occur only at the declared indices: use indexed endpoints and a prime chain with jumps ≤2B in every run outside the isolated high-gap slots. This is a separate arithmetic step, and the global top cap 77 must already be certified. For each affected triple, accept a valid deep bit, or read the three gaps and compute its depth-two entry. For a triple still above B, include the whole union of raw cones needed to recompute its affected depth-D cells. The other depth-two cones are already capped, so the max principle verifies all depth-D cells that are not explicitly recomputed. Merge all raw reads and share each selected bit across its covered neighboring triples. The bit location and which bit to inspect are part of the supplied witness; this is not an online discovery algorithm.

```
B   D  affected triples  still hot  distinct exact gaps  extra bits  exact D-cells
70  6                33          4                   72           2             17
68 10                63          7                  171           6             49
66 11                90          9                  256           8             74
63 15               138         18                  535          13            192
```
At B=70, the ordinary cap-70 chain uses 127,449 jumps, counted outside the isolated exceptions; the analogous counts at 68, 66, 63 are 132,252, 135,369, 142,357. These counts exclude the independent global cap-77 assertion and certification of the exceptional endpoint ranks. In particular the original full-patch bank remains cheaper in ordinary witness jumps, while the two-stage version uses many fewer exact gap values.

```js
console.log((()=>{
const N=1048576,M=16290089,s=new Uint8Array(M+1),p=[];for(let q=3;q*q<=M;q+=2)if(!s[q])for(let t=q*q;t<=M;t+=2*q)s[t]=1;for(let q=3;q<=M;q+=2)if(!s[q])p.push(q);const a=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2);
const out=[];
for(const [B,D] of [[70,6],[68,10],[66,11],[63,15]]){
 const E=[];const b=Uint8Array.from({length:N-2},(_,j)=>Math.abs(Math.abs(a[j+1]-a[j])-Math.abs(a[j+2]-a[j+1])));
 for(let j=0;j<N-2;j++)if(a[j]>B||a[j+1]>B||a[j+2]>B)E.push(j);
 const h=D-2,raw=new Set(),affected=new Set();
 for(const j of E)if(b[j]>B){for(let k=Math.max(0,j-h);k<=Math.min(j,N-D-1);k++)affected.add(k);for(let q=Math.max(0,j-h);q<=Math.min(N-1,j+h+2);q++)raw.add(q);}
 let m=0,prev=-1,f=0;for(const j of E){if(b[j]>B||j<=prev)continue;if([j,j+1,j+2].every(x=>raw.has(x)))continue;let best=-1;for(let k=j+2;k>=j;k--)if(a[k]&48){best=k;break}if(best>=0){prev=best;m++;}else{for(let k=j;k<=j+2;k++)raw.add(k);f++;}}
 for(const i of affected){const v=a.slice(i,i+D+1);for(let len=v.length;len>1;len--)for(let j=0;j<len-1;j++)v[j]=Math.abs(v[j+1]-v[j]);if(v[0]>B)throw Error("cap");}
 const ix=[];for(let i=0;i<N;i++)if(a[i]>B)ix.push(i);
 let jumps=0,j=0;for(const r of [...ix,N]){while(j<r){let k=j+1;if(p[k]-p[j]>2*B)throw Error("missed");while(k<r&&p[k+1]-p[j]<=2*B)k++;j=k;jumps++;}j=r+1;}
 out.push([B,E.length,E.filter(j=>b[j]>B).length,raw.size,m,f,affected.size,jumps]);
}return out;
})());
```
