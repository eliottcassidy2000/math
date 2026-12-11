# Logarithmically many new direction generators force every three-coloring to read one factor

2026-12-11 · Lagrange. **Exact for the multiquadratic Hadwiger direction rings, not for the whole plane.**

Take the independent trace-zero-mod-3 bank of the [saturated three-coloring theorem](lagrange_hadwiger_saturated_three_coloring_single_factor_20261211.md). Its residue algebra is F₉^g, g=2^d (d=r−1 in the notation there), indexed by the binary space V=F₂^d. Write i²=−1 in F₉. The monomial direction image consists of global powers of i times the real signs of the binary characters on V. All norm-one residue tuples lift to actual unit directions in the local ring.

**Theorem.** One may adjoin at most d+1 unit generators and use only their multiplicative closure together with the original bank, yet every proper three-coloring already reads exactly one factor, with both its axis coefficients nonzero. There are exactly 12g labeled colorings. At least d new generators are necessary. For odd d the exact minimum is d, and the same is true for d=0 and d=2. Previously, g standard-generator lifts gave a certificate by filling the whole residue group; the present certificate does not require that.

## Lower bound: axes must separate the factors

Write each direction tuple as i^{e(x)}, e(x) mod 4, and call e(x) mod 2 its axis. The original monomial directions have constant axis. If k new generators fail to separate two factors x and y by their k axis bits, every product direction has the same axis at x and y. A linear form taking the real coefficient at x plus the imaginary coefficient at y is then nonzero on all product directions: each direction reads exactly one of the terms. This is a genuine two-factor coloring. Thus x↦its axis code must be injective and 2^k≥g.

## Construction: the cube map separates both sites and site-pairs

Choose the least odd n≥d (if d=0 nothing needs proving). Embed V linearly in the field F=F_(2^n). Use n new generators whose axis bits at x are the binary coordinate bits of x³ in a fixed field basis: generator j has residue i^{Q_j(x)}, with Q_j the jth bit. The axis code is injective since 3 is prime to 2^n−1. Squaring the new generators gives the real signs (−1)^Q for *all* functions Q(x)=ℓ(x³) with ℓ a binary linear form on F.

Fix any realized axis pattern and choose one tuple realizing it. Any three-coloring on the product directions is affine on the residue algebra by triangular rigidity. Its evaluation on this tuple at x selects the corresponding real or imaginary coefficient, multiplied by an irrelevant sign; denote it v_x∈F₃. Multiplying the tuple by all original real characters and by the squares of the new generators must keep its evaluation nonzero. Thus
```
  Σ_x v_x (−1)^(a(x)+ℓ(x³)) ≠ 0  for all a∈V* and all ℓ∈F*.
```
Square this identity in F₃: every squared value is 1. The Walsh coefficient at a nonzero t∈V, in the variable a, is therefore zero. After grouping the two orders of each pair, it says
```
  Σ_{unordered {x,x+t}} v_x v_(x+t) (−1)^ℓ(x³+(x+t)³) = 0
                   for every ℓ.
```
For fixed t≠0, the values x³+(x+t)³ are distinct on the unordered pairs. Indeed they equal t³+t x²+t²x, and the linear part has kernel precisely {0,t}. Walsh inversion in ℓ (over F₃, where powers of 2 are invertible) now kills each product v_x v_(x+t) separately. Thus every axis pattern selects at most one nonzero coefficient.

The constant real and imaginary axes show that each coefficient vector has support exactly one. If those support sites are distinct, some generator separates their axes, and a global i if necessary selects both nonzero coefficients, a contradiction. Hence both supports coincide. Conversely every single-factor form with both coefficients nonzero works, giving 4g forms and hence 12g labeled colorings after translations of the color.

To realize this on an actual direction ring, adjoin one norm-one lift of each selected tuple and its inverse inside the local integral closure used in the saturated theorem. The enlarged direction ring has the same localization at 3 and hence the same residue algebra. Its monomial product directions span it additively, so the affine triangular rigidity applies as stated. Its full induced unit graph has the same three-colorings: the restricted product graph already forces a single factor, and its projection colors every actual edge. No claim is made that the lifted generators have rational trace.

The d=2 case can instead use the two coordinate bits x↦x₁,x₂ as axis selectors. The exhaustive 3^8-form replay below leaves exactly 16 linear forms (48 labeled colorings), proving optimality in that dimension. Whether d generators suffice for every larger even d is not settled here.

~~~js
const mul=(x,y,P)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&(1<<(31-Math.clz32(P))))x^=P}return z};
for(const [d,P] of [[1,3],[2,11],[3,11],[4,37],[5,37],[6,131]]) {
 const g=2**d, cub=x=>mul(mul(x,x,P),x,P);
 if(new Set(Array.from({length:g},(_,x)=>cub(x))).size!==g)throw Error([d,"axis code"]);
 for(let t=1;t<g;t++){
   const z=new Set();
   for(let x=0;x<g;x++)if(x<(x^t))z.add(cub(x)^cub(x^t));
   if(z.size!==g/2)throw Error([d,t,"pair separation"]);
 }
}
// d=2: just the two linear-axis rotations, no cubic coordinates needed.
{
 const G=4, D=[], mod=x=>(x%3+3)%3;
 for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let k=0;k<4;k++)
 for(let i=0;i<2;i++)for(let j=0;j<2;j++) {
   D.push(Array.from({length:G},(_,x)=>(k+(i+2*b)*(x&1)+(j+2*c)*(x>>1))%4));
 }
 let ct=0;
 for(let m=0;m<3**8;m++){
  const f=Array.from({length:8},(_,j)=>Math.floor(m/3**j)%3);
  if(D.every(v=>mod(v.reduce((s,e,x)=>s+(e<2?1:-1)*f[2*x+e%2],0))!==0))ct++;
 }
 if(ct!==16)throw Error(["d=2", ct]);
}
~~~

The cohomological Hopf-sheet and finite Artin-bank discussions suggested preserving the operations behind a list of tests, rather than treating the tests as independent marks. Here the squares of lifted directions supply real phase masks; their pair derivatives recover a support restriction from a much smaller bank.
