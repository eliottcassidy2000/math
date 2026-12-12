# A sharp binary staircase test for ordered spectral identities

[Hadamard's marked board](https://github.com/eliottcassidy2000/math/commit/634111e29c6e506dcedcad73670de1b70117ad1d) preserves ordered matrix products rather than their reversal classes. This gives a concrete version of the input test: for a nonzero free polynomial of degree $d$, matrices of size
$$s=1+\lfloor d/2\rfloor$$
suffice over *any* even finite field, **using only 0 and 1 in all actual matrix entries**. An explicit stencil of $2^{\lceil d/2\rceil}$ spectral reads recovers the square of any selected highest-degree word coefficient. This is a coefficient test, not a claim that every fixed word gets a nonzero read from the same assignment.

## Keep the arrows and toggle only the loops

Write the selected word in order on the staircase of matrix units
$$E_{00},E_{01},E_{11},E_{12},E_{22},\ldots$$
truncated after $d$ units. Build each letter's input matrix from the units carrying its label, holding all forward units fixed. Toggle each diagonal unit independently in a stencil. The output entry is $(0,s-1)$. Every contributing walk must traverse all $\lfloor d/2\rfloor$ forward units exactly once, because it never goes backward. Summing the stencil in characteristic two keeps only walks using every available loop at least once. The degree bound then forces using each loop exactly once, so the only surviving ordered walk spells the selected word. This argument does not rely on polynomial evaluation over an infinite field, polarization, or independent labels for repeated letters. It also discards all lower-degree terms if the polynomial is not homogeneous.

After subtracting the known singleton contribution and removing the known power of the spectral variable at each read, the Hadamard board outputs the square of this entry. Squaring is additive in characteristic two; the stencil therefore isolates the squared coefficient without first taking a square root of every reading.

The input dimension is sharp as a universal resolution threshold with unrestricted alphabet: the [Amitsur–Levitzki standard polynomial](https://doi.org/10.1090/S0002-9939-1950-0036751-9) of degree $2m$ vanishes on all $m\times m$ inputs, but is a nonzero free polynomial even in characteristic two. For any $d\ge2m$ its product with a word of the appropriate length gives a degree-$d$ obstruction. The all-matrix identity threshold is classical; the point of this form is a finite binary entry stencil directly compatible with the marked spectral read.

## Why “the inputs are themselves unmarked flip boards” changes the question

If the inputs must be *symmetric zero-diagonal* matrices rather than arbitrary palettes compiled by the two-lane lift, smaller-degree identities already appear. For example every such $3\times3$ matrix pair over any characteristic-two field satisfies
the following three independent degree-four relations:
$$X^2YX+XYX^2=0,\;\;Y^2XY+YXY^2=0,\;\;X^2Y^2+XYXY+YXYX+Y^2X^2=0.$$
Write $X=[u]_\times,Y=[v]_\times$ as cross-product matrices. Then $XY=vu^{\mathsf T}+(u\cdot v)I$ and $X^2=uu^{\mathsf T}+(u\cdot u)I$. The first sum expands to $(u\cdot u)(uv^{\mathsf T}+vu^{\mathsf T}+XY+YX)=0$, and the second follows by interchanging $u,v$. The two sums $X^2Y^2+Y^2X^2$ and $(XY)^2+(YX)^2$ both equal $(u\cdot v)(uv^{\mathsf T}+vu^{\mathsf T})$. Thus the relations are intrinsic, not merely coincidences on binary points. Literal binary ranks on three labels are $2,4,8,13$ by degrees 1 to 4, so these three span every degree-four binary two-letter relation. Four-label binary alternating inputs have full ranks through degree five, then rank 57 of 64 at degree six. No all-size restricted-input classification is asserted.

## Replay

The staircase check extracts one prescribed coefficient in each of 240 free polynomials, from 2,976 literal binary matrix evaluations. The second check builds the evaluation ranks of alternating binary inputs directly.

```js
console.log((()=>{
 const K=3;let seed=0x179b21;const rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};let checks=0,evals=0;
 for(let d=1;d<=10;d++)for(let j=0;j<24;j++){
 const s=1+(d>>1),W=Array.from({length:d},()=>rnd(K)),other=Array.from({length:12},()=>({w:Array.from({length:d},()=>rnd(K)),v:rnd(2)}));const c=rnd(2);other.push({w:W,v:c});
 const desired=other.reduce((a,{w,v})=>a^(w.every((x,i)=>x===W[i])?v:0),0);
 let all=0;
 for(let m=0;m<1<<Math.ceil(d/2);m++){
  const A=Array.from({length:K},()=>new Uint16Array(s));for(let j=0;j<d;j++){const i=j>>1;if(j&1)A[W[j]][i]|=1<<(i+1);else if(m>>i&1)A[W[j]][i]|=1<<i;}
  let z=0;
  for(const {w,v} of other)if(v){let p=1;for(const k of w){let q=0;for(let t=p;t;t&=t-1)q^=A[k][31-Math.clz32(t&-t)];p=q;}z^=p>>(s-1)&1;}
  all^=z;evals++;
 }
 if(all!==desired)throw Error("staircase");checks++;
 }return {checks,evals};
})());
console.log((()=>{
const output=[];
for(const s of [2,3,4]){
 const E=[];for(let i=0;i<s;i++)for(let j=i+1;j<s;j++)E.push([i,j]);
 const masks=Array.from({length:1<<E.length},(_,m)=>{let z=0;E.forEach(([i,j],k)=>{if(m>>k&1)z|=1<<(i*s+j)|1<<(j*s+i);});return z;});
 const I=Array.from({length:s},(_,i)=>1<<(i*(s+1))).reduce((a,b)=>a|b,0),M=(1<<s)-1;
 const mul=(A,B)=>{let C=0;for(let i=0;i<s;i++)for(let x=(A>>>(i*s))&M;x;x&=x-1){const j=31-Math.clz32(x&-x);C^=((B>>>(j*s))&M)<<(i*s);}return C;};
 const ds=[];
 for(let d=1;d<=8;d++){
  const D=1<<d,P=[],powers=Array.from({length:D},(_,i)=>1n<<BigInt(i));let rank=0;
  outer:for(const A of masks)for(const B of masks){
   let V=[I];for(let i=0;i<d;i++)V=V.flatMap(v=>[mul(v,A),mul(v,B)]);
   const R=Array(s*s).fill(0n);V.forEach((m,i)=>{for(let x=m;x;x&=x-1){const j=31-Math.clz32(x&-x);R[j]|=powers[i];}});
   for(let x of R){while(x){const k=x.toString(2).length-1;if(!P[k]){P[k]=x;rank++;break;}x^=P[k];}}if(rank===D)break outer;
  }ds.push([d,rank,D]);}
 output.push([s,ds]);
}return output;
})());
```
