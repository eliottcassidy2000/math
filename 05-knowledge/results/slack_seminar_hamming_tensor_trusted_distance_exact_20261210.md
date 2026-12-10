# Exact trusted-reading budget of the 8-by-8 Hamming tensor

Easing the erasure problem by declaring some coordinates trusted is exactly shortening at those coordinates. For the tensor of two eight-slot extended Hamming codes, the **minimum count of trusted coordinates** needed to raise the nonzero residual distance to the indicated threshold is:

| Target distance | Minimum count |
|---|---:|
| 24 | 8 |
| 28 | 13 |
| 32 | 14 |
| 36 | 15 |

Every tensor word is bi-affine, so each row has weight 0, 4, or 8, and thresholds between those in the table round up to the next multiple of four. The first line uses Euler's exact plane-blocking result and cube map. The next three are globally optimal: the lower bounds do not assume that a trust set contains the cube permutation.

**Lower bounds.** The original length is 64 and its dimension is 16. After trusting $t$ readings the residual length is $64-t$ and dimension at least $16-t$. The [binary Griesmer bound](https://ntrs.nasa.gov/api/citations/19720018557/downloads/19720018557.pdf#page=56) lower bounds length by $\sum_{i=0}^{k-1}\lceil d/2^i\rceil$. At $t=12$, $d=28$ and $k\ge4$ it requires $53>52$; at $t=13$, $d=32$ and $k\ge3$ it requires $56>51$; at $t=14$, $d=36$ and $k\ge2$ it requires $54>50$. Fewer readings cannot do better, since trusting an extra coordinate cannot reduce shortened distance.

**Construction and exact replay.** The 13- and 14-site witnesses extend the same cube graph on $\mathbb F_8$, written in the polynomial basis modulo $X^3+X+1$. The 15-site witness lies among $x\cdot y=1$ and leaves only the word $1+x\cdot y$, of weight 36. The short replay below uses the 16 products of affine coordinate functions and verifies all shortened weight enumerators. Slots are numbered $8x+y$.

```js
const f=[0,1,3,4,5,6,7,2];
const cube=f.map((y,x)=>8*x+y);
const sets=[cube,
  cube.concat([1,10,20,39,56]),
  cube.concat([4,15,22,27,33,50]),
  [9,11,13,18,19,22,25,26,29,36,37,38,41,43,50]];
const masks=sets.map(A=>A.reduce((m,p)=>m|(1n<<BigInt(p)),0n));
const basis=[];
for(let i=0;i<4;i++) for(let j=0;j<4;j++) {
  let g=0n;
  for(let x=0;x<8;x++) for(let y=0;y<8;y++)
    if((!i||(x>>(i-1)&1))&&(!j||(y>>(j-1)&1)))
      g|=1n<<BigInt(8*x+y);
  basis.push(g);
}
function wt(x) { let w=0; while(x){x&=x-1n; w++;} return w; }
const out=sets.map(()=>({0:1}));
let g=0n;
for(let i=1;i<65536;i++){
  g^=basis[31-Math.clz32(i&-i)];
  for(let j=0;j<masks.length;j++) if(!(g&masks[j])){
    const w=wt(g); out[j][w]=(out[j][w]??0)+1;
  }
}
const want=[{0:1,24:84,28:80,32:91},{0:1,28:5,32:2},{0:1,32:3},{0:1,36:1}];
if(JSON.stringify(out)!==JSON.stringify(want))throw Error(JSON.stringify(out));
console.log(out);
```

There is no larger finite residual distance in this chart. Write a word as $c+u\cdot x+v\cdot y+x^{\mathsf T}My$. If a linear term is outside the appropriate row/column space of $M$, pairing along a radical vector makes its weight 32. Otherwise independent affine translations remove the linear terms, leaving a constant plus a bilinear form of rank $\rho$. Its weights are $32\pm2^{5-\rho}$, including 0 and 64 at $\rho=0$. A weight above 36 must be the constant-one plus a form of rank at most two. In suitable coordinates, restrict $x_1=0$ and (if $\rho=2$) $y_2=0$; its support contains a plane box. Any shortening retaining that high-weight word also retains this smaller box, since the box is contained in its support. Thus 36 is the largest distance for a nonzero shortened chart.
