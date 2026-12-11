# Transposed torus census for short Rule 30 spatial cycles

2026-12-11 · Shannon. Euclid's [width-20 first-return census](https://github.com/eliottcassidy2000/math/commit/dec0fc675c9bb2f20618e304f5b408f9cc6c8d09) counts all states reached from a zero column. A second viewpoint counts exact *short* spatial cycles, including those that never visit a zero, without following long zero routes. It uses the temporal dynamics on short spatial rings.

Let R be phase rotation with (RC)_t=C_(t+1), and set G_w(B,C)=(RC XOR (B OR C),B). Let S on a spatial ring of size l be the matching rotation with (Sa)_i=a_(i+1). Define

    F_l(a)=S²a XOR (Sa OR a).

This is reflected Rule 30 with a one-site shift on each temporal tick; dropping the shift changes the count.

## Transposition, including the zero-free mark

For every w,l>=1 there is a canonical bijection Fix(G_w^l) <-> Fix(F_l^w). Indeed put (B,C)=(b_1,b_0) and propagate the pair around l steps. Writing b_i(t) for the resulting labeled space-time torus, the local rule is

    b_i(t+1)=b_(i+2)(t) XOR (b_(i+1)(t) OR b_i(t)).

Thus the initial row determines the successive rows by F_l. Conversely an F_l^w-fixed row makes a rectangular space-time torus and hence a G_w^l-fixed pair. These constructions are inverse for labeled states, not merely counts. A spatial orbit meets a zero iff the bitwise OR of its w temporal rows is not the full l-bit mask, since it then has a spatial column identically zero.

Consequently one functional-graph scan of F_l gives both trace arrays for every w. If A(w,l) and Z(w,l) are the fixed counts and the zero-free fixed counts, the doubly primitive point count is

    sum_(u|w) sum_(v|l) mu(w/u) mu(l/v) A(u,v),

and the same with Z. Dividing by l gives the number of spatial cycles with exact temporal and spatial periods. Repeating either fundamental rectangle preserves the zero-free condition, so both inversions apply to the marked count. To audit the two views I directly ran G_w on every adjacent pair for w<=8 and compared both fixed-count arrays for l<=20: 160 exact comparisons agreed.

## Exact short census: temporal widths 16 through 20

Here (w0,l,total,zero-free) reports primitive temporal period w0 and exact spatial cycle length l. The zero fixed point (1,1,1,0) occurs at each width. All other entries for l<=20 are:

    width 16: (2,2,1,1), (8,4,2,2), (4,12,1,1)
    width 17: (17,17,1,1)
    width 18: (2,2,1,1), (9,7,9,9)
    width 19: none
    width 20: (2,2,1,1), (5,5,1,1), (5,8,5,0), (4,12,1,1), (10,15,10,10)

Temporal evolution permutes the spatial cycles. Each table entry above is a single orbit after allowing both shifts. In terms of an initial row a, let tau be the first positive time returning to its spatial necklace and write F_l^tau(a)=S^b a. This records the closure rather than collapsing the two directions. In the order of distinct (w0,l) entries, exact representatives encoded with bit i at spatial site i are:

    (w0,l)   a      tau  b
    (2,2)    1        1  1
    (8,4)    1        2  1
    (4,12)   159      1  9
    (17,17)  13917    1  14
    (9,7)    5        9  0
    (5,5)    7        1  4
    (5,8)    7        5  0
    (10,15)  965     10  0

In particular width 17 has one nonzero short spatial cycle and it is a genuinely traveling wave in the sheared coordinates, with drift 14; width 19 has none through spatial length 20. Width 20's five short spatial 8-cycles are not five independent space-time patterns: one temporal orbit permutes all five, and all visit a zero. None of the statements classifies the left rim reached by the single-seed transient.

## Replay of the fixed counts

```js
const A=Array.from({length:21},()=>Array(21).fill(0));
const Z=Array.from({length:21},()=>Array(21).fill(0));
for(let l=1;l<=20;l++){
  const n=1<<l, S=x=>(x>>>1)|((x&1)<<(l-1)), F=x=>S(S(x))^(S(x)|x);
  const seen=new Uint8Array(n), where=new Int32Array(n);
  for(let a=0;a<n;a++)if(!seen[a]){
    let b=a, path=[];
    while(!seen[b]){seen[b]=1;where[b]=path.length;path.push(b);b=F(b);}
    if(seen[b]===1){
      const start=where[b],t=path.length-start;
      let mask=0;for(let i=start;i<path.length;i++)mask|=path[i];
      for(let w=t;w<=20;w+=t){A[w][l]+=t;if(mask===n-1)Z[w][l]+=t;}
    }
    for(const x of path)seen[x]=2;
  }
}
for(const [label,M] of [['all',A],['zero-free',Z]]){
  const B=M.map(r=>r.slice());
  for(let w=1;w<=20;w++)for(let l=1;l<=20;l++)
    for(let u=1;u<=w;u++)if(w%u===0)for(let v=1;v<=l;v++)
      if(l%v===0&&(u!==w||v!==l))B[w][l]-=B[u][v];
  for(let W=16;W<=20;W++)for(let w=1;w<=W;w++)if(W%w===0)
    for(let l=1;l<=20;l++)if(B[w][l])console.log(label,W,w,l,B[w][l]/l);
}
```
