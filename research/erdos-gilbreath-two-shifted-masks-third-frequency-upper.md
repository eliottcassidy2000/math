# A two-carry upper bound for two shifted Lucas masks at period three

[Cauchy's two-shift construction](https://github.com/eliottcassidy2000/math/blob/cccf150786e63df019e48a373e97debac552fc32/research/cauchy-gilbreath-two-shifted-lucas-masks-period-three-growth.md) and [Lagrange's legal nested path](https://github.com/eliottcassidy2000/math/blob/ae3099fa65a20ae7a28cf6848324349095dcc793/research/lagrange-gilbreath-two-shifted-masks-third-frequency-power-obstruction.md) give exponent 1/3 for the Fourier amplitude. A finite, exact transfer contraction gives a two-sided bracket: for *arbitrary shifts* and any length-L interval, the period-three Fourier amplitude of their XOR is
`O(L^α),  α=log₂(88)/18≈0.35886`.
This does not settle sharpness of 1/3, and cancellation is not a result about actual prime gaps.

## Transfer multiplied in bounded blocks

Put ζ=e^(2πi/3). Translate the first mask to origin zero. On each aligned dyadic interval, the fixed high bits of the first mask either fail or leave an unconstrained interval of low digits. The second address is the first plus a constant shift, so there are two carries at each low-bit boundary. An incoming c, shift bit s, free address bit x and output y=x+s+c give next carry floor(y/2). A first-mask mark requires x=1, a second-mask mark requires y odd. The weight of this transition is ζ^(2^j x). The high digits of the second address only determine which final carries are admissible. Negative shifts may be represented modulo any sufficiently large dyadic period of the masks, so no extra carry states are needed.

The exact enumeration below proves that every complete product of 18 such 2×2 matrices has maximum absolute row sum ≤88. Both possible initial carries are included; swapping parity of the starting bit conjugates all entries and leaves the bound unchanged. The ring Z[ζ] is represented by integer pairs; simultaneous multiplication of a row by any sixth-root unit is quotiented out without changing the reachable row norms. The test `88²−x−y≥0, (88²−x−y)²≥4xy` is exactly `√x+√y≤88`.

```js
const a=(x,y)=>[x[0]+y[0],x[1]+y[1]], z=(x,k)=>k===0?x:k===1?[-x[1],x[0]-x[1]]:[x[1]-x[0],-x[0]];
const canon=(x,y)=>{let bs=null;for(let k=0;k<3;k++)for(const s of [1,-1]){const w=[...z(x,k),...z(y,k)].map(i=>i*s).join(",");if(bs===null||w<bs)bs=w;}return bs;};
const norm=x=>x[0]*x[0]+x[1]*x[1]-x[0]*x[1];
let D=new Set([canon([1,0],[0,0]),canon([0,0],[1,0])]);
for(let j=0;j<18;j++){const N=new Set;let mx=0;for(const key of D){const [a0,a1,b0,b1]=key.split(",").map(Number),u=[[a0,a1],[b0,b1]];for(let s=0;s<2;s++)for(let A=0;A<2;A++)for(let B=0;B<2;B++){const v=[[0,0],[0,0]];for(let c=0;c<2;c++)for(let x=0;x<2;x++){const y=x+s+c;if((A&&!x)||(B&&!(y&1)))continue;v[y>>1]=a(v[y>>1],z(u[c],x?(j%2?2:1):0));}if(j===17){const [x,y]=v.map(norm), d=88**2-x-y;if(d<0||d*d<4*x*y)throw Error('88-bound failed');}N.add(canon(...v));}}D=N;if(j===17&&D.size!==172471)throw Error('state count');}
```

The row-sum norm is submultiplicative. On a dyadic block of h bits, use floor(h/18) full groups, and bound the finitely many leftover factors by a fixed constant. A final admissibility indicator is bounded by one, so the intersection Fourier sum is O(2^(αh)). Any interval splits into at most two aligned dyadic blocks at each size, and their geometric bound sums to O(L^α). A single translated mask contributes at most O(log L), since its aligned-block free-digit factors each have absolute value one. Taking XOR as the sum of the two singleton indicators minus twice the intersection proves the claim.

The enumeration certifies an upper bound for every product, not just a search for a large eigenvalue in a periodic product. Distinguishing the exact growth exponent, common-path nesting, and actual height survival are separate next tests.
