# All elementary rules: Pascal symmetries and fixed-center affine controls

The [Wolfram Prize](https://rule30prize.org/) concerns the fixed center of Rule 30 from one live cell, not a moving characteristic. This classifies two exact Pascal symmetries across all 256 elementary rules and the fixed center of their affine members. It does not solve a prize.

For the adjacent absolute-difference operator on integer sequences, reduction mod two intertwines it exactly with D=I+σ, where σ shifts one cell. A change to centered coordinates gives the Rule 90 stencil on interleaved sublattices. This holds at every height without knowing which operand was larger, but it does not force an odd entry to equal one.

## Exact symmetry

For any finite-radius binary cellular automaton F, **commuting with D is equivalent to being homogeneous linear**. If F commutes with D it commutes with D^(2^j)=I+σ^(2^j). Choose 2^j larger than the local dependence width; the two input blocks are independent. The equation on a cell becomes f(U+V)=f(U)+f(V), which says f is linear and has constant zero. The converse holds since linear spatial stencils commute.

Among the elementary rules, the eight strict commuters are 0,60,90,102,150,170,204,240. There are exactly twelve rules for which the second iterate equals the original local table at offsets −2,0,+2: 0,60,90,102,150,153,165,170,195,204,240,255. The truth-table certificate below exhausts this second test. All twelve are affine: for F(x)=Lx+d1 and s=L(1), the second step has constant d(1+s), versus constant d in the spaced stencil. Thus precisely the affine rules with ds=0 pass this test. The census by Boolean degree is 2 constant, 14 genuine degree-one, 112 quadratic and 128 cubic.

**Linear filtering cannot hide the nonlinearity.** For any nonlinear local Boolean table, some translation orbit of its highest-degree monomials has a nonzero Laurent polynomial of coefficients. Applying a nonzero finite linear spatial filter to the output multiplies that orbit polynomial by the filter polynomial. A Laurent polynomial ring over F₂ has no zero divisors, so the degree survives. Thus no such filter makes the one-step rule affine on all inputs. This does not preclude nonlinear transformations or identities specific to one seed.

## All sixteen affine fixed centers

Let L=aσ^(-1)+b+cσ. For t≥1, split L^t into factors at the nonzero binary places of t. In any term with nonzero displacements the largest such place exceeds the sum of all smaller ones, so the center only gets the choice of zero displacement throughout. Its pulse coefficient is b, independent of t≥1. The uniform background obeys h_(t+1)=s h_t+d, h_0=0, and the fixed center is b+h_t. Thus four affine rules alternate after t=1 (ds=1); the other twelve are constant there. Removing the uniform background also gives the exact dyadic Frobenius formula for every affine stencil.

## Exact finite replay

```js
const f=(r,a,b,c)=>(r>>(4*a+2*b+c))&1;
const dy=[],comm=[],counts=[0,0,0,0];
for(let r=0;r<256;r++){
 const v=Array.from({length:8},(_,i)=>r>>i&1);
 for(let j=0;j<3;j++)for(let i=0;i<8;i++)if(i>>j&1)v[i]^=v[i^(1<<j)];
 let d=0;
 for(let i=0;i<8;i++)if(v[i])d=Math.max(d,(i&1)+((i>>1)&1)+(i>>2));
 counts[d]++;
 let a=true,c=true;
 for(let n=0;n<32;n++){
  const [u,v,w,x,y]=Array.from({length:5},(_,i)=>n>>i&1);
  a&&=f(r,f(r,u,v,w),f(r,v,w,x),f(r,w,x,y))===f(r,u,w,y);
  if(n<16)c&&=f(r,u^v,v^w,w^x)===(f(r,u,v,w)^f(r,v,w,x));
 }
 if(a)dy.push(r);if(c)comm.push(r);
}
if(counts.join()!=[2,14,112,128].join()||
   dy.join()!=[0,60,90,102,150,153,165,170,195,204,240,255].join()||
   comm.join()!=[0,60,90,102,150,170,204,240].join())throw Error("classification");
```

The classification separates control cases from what still requires a nonlinear argument. It makes no claim about the fixed-seed Rule 30 center's frequency, period or computational complexity.
