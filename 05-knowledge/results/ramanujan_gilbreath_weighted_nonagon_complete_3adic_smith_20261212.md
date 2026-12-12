# Weighted nonagon: the complete 3-primary critical group

This supplies the remaining prime in [Weil's weighted nonagon calculation](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9), including every positive switch weight divisible by three. No affine Fourier transform over the integral 3-adics is used. The unweighted and 3-adic unit sector agrees with [Cauchy's independent computation](https://github.com/eliottcassidy2000/math/commit/0fdc993fb823514bb4f022b14ec1ca56ee94b324).

## Complete rules

In a histogram (a₀,a₁,...) the entry a_j means a_j factors of order 3^j, counting the units in a₀. Start with the shallow table unless the residue is in one of the five root balls.

| t mod 27 | Histogram |
|:---|:---|
| 3 does not divide t | (91,8,1,7) |
| 3 | (48,35,8,9,4,3) |
| 6 or 15 | (48,43,6,7,3) |
| 9 | (48,24,27,1,4,3) |

For a root ball, put k=v₃(t−c)≥3 for the corresponding center c in Z₃. Add the moving histogram starting at exponent k to the fixed histogram starting at exponent zero, adding entries at overlaps. The two quadratic centers c=3u are distinguished by u≡0 or 1 mod 3, where 23u²+34u+12=0. These are unique lifts, since the derivative at both residues is a unit.

| c mod 27 | Center c | Fixed histogram | Moving histogram starting at k |
|---:|:---|:---|:---|
| 0 | 0 | (48,24,24) | (3,1,4,3) |
| 24 | −3 | (48,43,6,7) | (0,0,3) |
| 12 | −3/2 | (48,35,8,8) | (0,1,4,3) |
| 18 | quadratic, u≡0 | (48,24,19) | (8,1,4,3) |
| 21 | quadratic, u≡1 | (48,35,0,8) | (8,1,4,3) |

In particular the t≡0 mod 27 tail has an 11-factor packet split across four consecutive exponents, and both quadratic centers release sixteen factors over four consecutive exponents. Merely knowing the determinant's valuation doesn't give these splits.

## Why the finite certificate covers arbitrarily deep weights

Let A(t) be the 107×107 grounded Laplacian, constructed directly on affine intersection-point and ordered-direction indices. The [characteristic-zero block determinants](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb) give the exact nullities at the five centers: 11, 3, 8, 16, 16. To see that rank calculation uses no integral splitting, work over a field containing the third roots of unity. At each center, the indicated number of blocks lose one rank: the three constant-mode 2-blocks and eight nontrivial 3-blocks at zero; the trivial alternating 3-space at −3; eight 1-blocks at −3/2; sixteen 4-blocks at either quadratic root. Each determinant vanishes to order one per lost mode: distinct centers and each scalar polynomial factor have simple roots (for the trivial alternating space, treat its three identical scalar blocks separately). Equivalently, the determinant's vanishing order bounds nullity above and the displayed blocks attain that bound. Passing from the full Laplacian to the grounded one deletes exactly the constant direction, by an integral congruence with the all-one vector as final basis vector.

At each center, exact modular elimination finds the indicated fixed histogram; the computed rank and the field nullity show it accounts for every nonzero pivot. All of its exponents are at most three. Fix integral Smith bases at c, putting A(c) into diag(D,0), and write h=t−c and
```
A(c+h) = [ D+hE   hB ]
         [   hC   hF ].
```
For k=v₃(h)≥7 the upper block has the same finite Smith factors as D, and 27(D+hE)^−1 is integral. Clear both off-diagonal blocks by integral operations. The remaining block is h times F−hC(D+hE)^−1B. The expression in parentheses agrees with F modulo 3^(k−3), hence modulo 81. A single precision-11 computation at k=7 in each ball resolves the moving exponents after subtraction of k (all at most three), so the bracket is known at every deeper k. This proves the entire infinite tail.

For shallow residues the replay checks each residue modulo 3^6 not in the five balls; all 107 pivots are seen below that precision. For each shell k=3,4,5,6 in each ball it checks every residue at precision one more than the largest predicted exponent. A complete histogram modulo 3^K with all 107 exponents below K is invariant under changing t by a multiple of 3^K. Those checks cover the finite complement of the deep balls, not just some small weights. The proof therefore gives all primary factors at all positive integral t.

## Exact replay (1,540 tests)

```js
function build(t){
 const pairs=[0,1,2,3].flatMap(d=>[0,1,2,3].filter(e=>e!==d).map(e=>[d,e]));
 const id=(d,e)=>pairs.findIndex(([a,b])=>a===d&&b===e);
 const dirs=[[1,0],[0,1],[1,1],[1,2]], A=Array.from({length:107},()=>new Int32Array(107));
 for(let p=0;p<9;p++)for(const [i,[d,e]] of pairs.entries()){
  const r=12*p+i;if(r>=107)continue;
  A[r][r]=4+t;const opp=12*p+id(e,d);if(opp<107)A[r][opp]=-t;
  const [u,v]=dirs[d],x=Math.floor(p/3),y=p%3;
  for(let z=1;z<=2;z++)for(let f=0;f<4;f++)if(f!==d&&f!==e){
   const c=12*(3*((x+z*u)%3)+(y+z*v)%3)+id(d,f);
   if(c<107)A[r][c]=-1;
  }
 }
 return A;
}
function smith(t,K){
 const A=build(t), n=A.length, R=[];
 let m=3**K,r=0;
 for(const v of A)for(let j=0;j<n;j++)v[j]=(v[j]%m+m)%m;
 const inv=(a,m)=>{let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return (x%m+m)%m;};
 for(let k=0;k<K&&r<n;k++){
  const base=r;
  for(let j=r;j<n&&r<n;j++){
   let i=r;while(i<n&&A[i][j]%3===0)i++;
   if(i===n)continue;
   [A[i],A[r]]=[A[r],A[i]];
   if(j!==r)for(const v of A)[v[j],v[r]]=[v[r],v[j]];
   const w=A[r], z=inv(w[r],m);
   for(let s=r;s<n;s++)w[s]=(w[s]*z)%m;
   for(let a=r+1;a<n;a++){
    const v=A[a], f=v[r];
    if(f)for(let s=r;s<n;s++)if(w[s]){
     const b=v[s]-f*w[s]%m;v[s]=b<0?b+m:b;
    }
   }
   r++;j=r-1;
  }
  R.push(r-base);m/=3;
  for(let i=r;i<n;i++)for(let j=r;j<n;j++){if(A[i][j]%3)throw Error("pivot");A[i][j]/=3;}
 }
 return R;
}
const val=x=>{if(!x)return Infinity;let n=0;for(;x%3===0;x/=3)n++;return n;};
const quad=t=>23*t*t+102*t+108;


const mod=(a,m)=>(a%m+m)%m;
function lift(u){
 let m=3;
 for(let z=1;z<12;z++){
  const choices=[u,u+m,u+2*m].filter(v=>{
   const x=BigInt(v);return (23n*x*x+34n*x+12n)%BigInt(3*m)===0n;
  });
  if(choices.length!==1)throw Error("Hensel");u=choices[0];m*=3;
 }
 return 3*u;
}
const roots=[0,-3,mod(-3*((3**13+1)/2),3**13),lift(0),lift(1)];
const baseline=[[48,24,24],[48,43,6,7],[48,35,8,8],[48,24,19],[48,35,0,8]];
const slides=[[3,1,4,3],[0,0,3],[0,1,4,3],[8,1,4,3],[8,1,4,3]];
const shallow={unit:[91,8,1,7],3:[48,35,8,9,4,3],6:[48,43,6,7,3],9:[48,24,27,1,4,3],15:[48,43,6,7,3]};
const find=t=>roots.findIndex(r=>mod(t-r,27)===0);
const want=(i,k)=>{
 const r=baseline[i].slice();slides[i].forEach((v,j)=>{
  if(v)r[k+j]=(r[k+j]??0)+v;
 });return Array.from(r,x=>x??0);
};
let checks=0;
const assert=(t,K,R)=>{
 const A=smith(t,K).slice();while(A.length&&A.at(-1)===0)A.pop();
 if(A.join()!==R.join())throw Error(JSON.stringify({t,K,A,R}));checks++;
};
for(let t=1;t<729;t++)if(find(t)<0)
 assert(t,6,shallow[t%3?"unit":t%27]);
for(const [i,r] of roots.entries()){
 assert(r,10,baseline[i]);
 const deep=mod(r,3**8)+3**7;
 assert(deep,11,want(i,7));
 for(let k=3;k<=6;k++){
  const W=want(i,k),K=W.length,c=mod(r,3**k);
  for(let t=c;t<3**K;t+=3**k)if(mod(t-r,3**(k+1)))assert(t,K,W);
 }
}

if(checks!==1540)throw Error("coverage");
```
