# One shared chart reduces the four-pair stencil from eight to seven

[Euclid's pair interpolation](https://github.com/eliottcassidy2000/math/commit/11f06781eb3b7dd1bd864932f44d86d91f177b53) turns a physical 2s-spoke mixed Pfaffian read into the top coefficient of a multiaffine polynomial in s contact parameters. Independent interpolation blocks over F_4 use eight charts for four pair parameters. A glued stencil takes **exactly seven** in this interpolation model, even if a deterministic reader may choose its evaluations adaptively. The lower bound is not for arbitrary physical spectral probes exploiting extra Pfaffian structure.

## Two affine lines sharing one marked evaluation

More generally over any even field K=F_q, q>=4, the top coefficient of a multiaffine polynomial in q variables takes at most 2q−1 scalar charts. Write these variables as (y_1,...,y_(q−1),x). Pick two directions a,b in K^(q−1), all coordinates nonzero, with distinct products of coordinates. For a line through zero, summing f(ta) over t in K extracts the top coefficient in y multiplied by product(a_i), because the powers t^j sum to zero for 0<=j<q−1, and sum to one at q−1. In particular let A=1/product(a_i) and B=1/product(b_i).

For t≠0 use (ta,0) with weight A, and (tb,1) with weight B. Add the single chart (0,c) with weight A+B, where c=B/(A+B). This one chart exactly replaces the two missing t=0 evaluations, with weights A at x=0 and B at x=1, since the response at y=0 is affine in x. The sum of the two completed line stencils reads the difference between the top y-coefficients at x=0 and x=1, hence the required top coefficient in all q variables. There is no identification of full charts with different colors: only their readouts on this affine slice are combined.

This is also a nested physical bank. Place x last. The first line and the glued point project to an entire q-point diagonal in the earlier parameters, enough for each earlier prefix by ordinary interpolation. At q=4 take a=(1,1,1), b=(omega^2,1,1), A=1, B=omega, and c=omega^2, with omega²+omega+1=0. A block of four now costs seven rather than eight; tensor independent blocks to get at most 7^floor(s/4) times (1+s mod 4) charts over F_4. For any q>=4 one can use blocks of q with cost 2q−1.

## Why six charts are impossible over F_4 for four pair parameters

Suppose there are six evaluations, viewed as six indexed rows of four field values. A smaller bank can be padded to six without harming recovery. Restricting to polynomials with a monic factor in a selected coordinate discards the rows at the root of that factor. The surviving rows must still be capable of extracting the top coefficient in the remaining coordinates. In j variables at least j+1 rows are needed: with at most j, assign different coordinates to the rows, and choose a product of monic factors vanishing at all those rows but with top coefficient 1.

Thus every single-coordinate fiber has size at most two (at least four rows must survive), and the union of two fibers from distinct coordinates has size at most three (at least three survive). Each coordinate must contain at least two disjoint double fibers, because it has six rows and at most four field values. Pick two doubles of the first coordinate, which together occupy four rows. Every double in any other coordinate must meet both chosen doubles by the union rule, so lies in those four rows. Each other coordinate therefore pairs those same four rows in a perfect matching. It must differ from the first pairing and from every other pairing, or identical double fibers could not meet the other double of that pairing. There are only three pairings on four rows, not four. This rules out six, and proves optimality for adaptive deterministic reads as well: take the six points on the all-zero transcript. If the top coefficient were determined there, it would be in the span of those six evaluation functionals by linear algebra, which the argument rules out.

## Literal replay

Use integer field labels [0,1,omega,omega²]. The stencil checks every four-variable monomial and is compared to all sixteen paired binary switches on eight literal graph cores in both parities. The first three-variable prefix uses the diagonal (including the projected shared chart).
```js
const mul=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0);
const stencil=[];
for(let t=1;t<4;t++){stencil.push([1,[t,t,t,0]]);stencil.push([2,[mul(3,t),t,t,1]]);}
stencil.push([3,[0,0,0,3]]);
for(let k=0;k<=4;k++)for(let m=0;m<(1<<k);m++){
 const slice=k===4?stencil:[[1,[0,0,0]],[1,[1,1,1]],[1,[2,2,2]],[1,[3,3,3]]].slice(0);
 let v=0;for(const [w,x] of slice){let u=w;for(let j=0;j<k;j++)if(m>>j&1)u=mul(u,x[j]);v^=u;}
 if(k===3||k===4){if(v!==(+(m===(1<<k)-1)))throw Error("stencil moment");}
}
function half(B){
 const n=B.length,D=new Int32Array(1<<n);D[0]=1;
 const scale=(a,f)=>{const hi=(a>>>1)&0x55555555,tt=(((a&0x55555555)^hi)<<1)^hi;return ((f&1)?a:0)^((f&2)?tt:0);};
 for(let S=1;S<D.length;S++){
  const j=31-Math.clz32(S&-S),T=S^(1<<j);let v=D[T];
  for(let W=T;W;W&=W-1){const x=W&-W,k=31-Math.clz32(x),f=B[j][k];if(f)v^=scale(D[T^x],f)<<2;}D[S]=v;
 }return D.at(-1);
}
function chart(B,U,T){
 const V=[];for(let i=0;i<8;i+=2){const a=U[i],b=U[i+1],t=T[i>>1];V.push(a.map((x,j)=>x^mul(t^1,b[j])),b.map(x=>mul(t,x)));}
 const n=B.length,k=V.length;
 return half(Array.from({length:n+k},(_,i)=>Array.from({length:n+k},(_,j)=>i<n&&j<n?B[i][j]:i<n?V[j-n][i]:j<n?V[i-n][j]:0)));
}
let seed=2017;const rn=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&3;};
for(const n of [8,9])for(let trial=0;trial<4;trial++){
 const B=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=0;j<i;j++)B[i][j]=B[j][i]=rn();
 const U=Array.from({length:8},()=>Array.from({length:n},rn));
 let a=0,b=0;
 for(let k=0;k<16;k++)a^=chart(B,U,Array.from({length:4},(_,j)=>k>>j&1));
 function scale(v,w){const hi=(v>>>1)&0x55555555,tt=(((v&0x55555555)^hi)<<1)^hi;return ((w&1)?v:0)^((w&2)?tt:0);}
 for(const [w,x] of stencil)b^=scale(chart(B,U,x),w);
 if(a!==b)throw Error("physical mixed polynomial mismatch");
}
console.log({stencil,physical:8});
```
