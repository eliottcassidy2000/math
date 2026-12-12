# Three marked Kneser colors split into 8, 7, and 3-dimensional harmonics

For the [35-line physical carrier KG(7,3)](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84), mark the edges omitting three particular neighbors with weights a,b,c. The other four colors have weight one. Put x=a+b+c, y=ab+ac+bc, z=abc. The exact tree polynomial is
```
τ(a,b,c) = 64 F₀ F₁³ F₂²

F₀ = 3yz + 6y² + 4xz + 15xy − 14z
F₁ = 20z² + 71yz + 44y² + 132xz + 129xy + 88z
       + 72x² + 86y + 96x + 32
F₂ = 3y + 4x + 4.
```
Setting one variable to one recovers the [two-color Petersen formula](https://github.com/eliottcassidy2000/math/commit/ce0a1a40bd74e82bb0f547ebbbe0328f8c82e9f3). The factors give the full three-color joint count law of a uniform spanning tree after normalization. They are not assumptions of independence between the physical colors. The same decomposition gives an exact small-matrix Smith read at every prime p≥5.

## Marks and the four-point background

For a triple, let A be the subset of the three marks it contains, and k_A=3−|A| its number of background items. Each of the eight charts A is a subset space of the other four items. On that space the relevant harmonics of degrees j=0,1,2 have dimensions 1,3,2, with degree j allowed only if j≤min(k_A,4−k_A). Use constants for degree zero, contrasts of the form 1[i∈U]−1[j∈U] for degree one, and products of two contrasts on disjoint pairs for degree two. The multiplicity spaces over the charts thus have sizes 8,7,3. Taking one constant function, three coordinate contrasts and two independent contrasting products gives an orthogonal decomposition by degree. This can be seen directly from subset sums; the products sum to zero both overall and on the sets containing a prescribed item.

Between two different charts A,B there are edges only if A and B are disjoint and |A∪B|≥2. If |A∪B|=2 the missing mark supplies the edge weight; otherwise the missing item is in the background and weight is one. For the sum over background subsets disjoint from a given one, each contrast reverses sign and consumes one available slot. On degree j the count therefore multiplies by
```
               (−1)^j binom(4−k_A−j, k_B−j).
```
Indeed, if the starting set contains one item from every contrasted pair, the destination must pick the opposite item from every such pair. If a contrast vanishes on the starting set, either its two remaining choices cancel or neither is available. The untouched slots are the displayed binomial choice.

This gives an explicit matrix L_j: diagonal 1+|A| plus the sum of weights of all marks not in A, and off-diagonal the negative of the signed count times the rule's edge weight. Hence the full Laplacian is spectrally L₀ ⊕ L₁^⊕3 ⊕ L₂^⊕2. The exact determinants of L₁ and L₂ are 2F₁ and 2F₂. The cofactor of L₀ deleting its empty-mark chart is 8F₀. The left null vector of the quotient is the vector of chart sizes, with sum 35 and empty-mark size four. Consequently dividing that cofactor by four gives the contribution to the full tree count. These determinant evaluations use only the small blocks and the symbolic replay below. The generic connected case gives the polynomial identity for all weights by continuation.

The same change of basis is integral away from 2 and 3. The constant norms are chart sizes 1,4,6; the degree-one Gram determinant is 4·binom(2,k_A−1)^3; the two degree-two products can be chosen with Gram determinant 12. Thus the indicated vectors are a basis over Zₚ for p≥5. The torsion of the direct sum of the three small block cokernels (with repeats 1,3,2 and the constant free direction ignored) gives the exact p-primary critical group for any nonnegative integer weights of a connected specialization. This is an 8-, 7-, and 3-dimensional integral test, not just the determinant valuation. It does not address integral splitting at 2 or 3.

## Three consequences of the three-color law

Each of F₀,F₁,F₂ has nonnegative **monomial** coefficients in a,b,c. The apparent negative term in F₀ disappears because 15xy−14z=15Σ_sym a²b+31abc. Thus τ(a,b,c)/τ(1,1,1) is the probability generating function for a sum of six independent vector reads, one from F₀, three from F₁ and two from F₂. For example F₀'s support uses at least two of the three colors, making the two-color omission obstruction transparent.

For distinct colors i,j,k their mixed third cumulant is positive, exactly 186/42875. To check it, let m be the single-color third cumulant. The one-color law gives m=558/8575. Summing cumulants against the fixed total 34 shows κ(i,i,j)=−m/6 and κ(i,j,k)=m/15. Thus negative pair covariance does not imply a negative third mixed cumulant in this uniform tree law.

The three-color formula captures any weight system whose four background weights agree, after a uniform scaling if that common weight is nonzero. It does not identify the general seven-weight polynomial, or imply any global shtuka descent.

## Archive connections

- [Kneser girth transition and Petersen duality](https://github.com/eliottcassidy2000/math/commit/a91cf4c477a23738c10b58875153028af1ae91b8) tracks structural changes when extra marked slots are used. Here three marks leave a four-item subset space with a new degree-two factor, rather than the single Petersen block of the two-mark read.
- [Cubic flags from pair harmonics and orientation](https://github.com/eliottcassidy2000/math/commit/60ee7fe0443f94bc7d1e9667cc75aca3d0b41529) motivates keeping higher harmonic information when lower observations already separate many cases. The exact positive third cumulant here is invisible to the sign of the pair covariance.
- [Two fixed Borsuk contacts and hexagonal sectors](https://github.com/eliottcassidy2000/math/commit/e79168f7720b679db48dcdd29ac3f8a84d792e3d) separates fixed marks from the background before applying a small decomposition. Here the partition is of a Laplacian rather than a diameter-one set.

## Replay

Checks all three determinant expansions as exact polynomials in the elementary symmetric functions, then compares with the physical 34×34 tree cofactor at 64 triples of weights.
```js
const pc=x=>{let m=0;for(;x;x&=x-1)m++;return m;};
function choose(n,k){if(k<0||n<k||n<0)return 0;let c=1;for(let i=1;i<=k;i++)c=c*(n-k+i)/i;return c;}
const var0=[1,32,1024],one=()=>new Map([[0,1n]]),linear=a=>new Map(a.filter(x=>x[1]).map(([k,v])=>[k,BigInt(v)]));
function add(x,y,s=1n){const z=new Map(x);for(const [k,v] of y){const q=(z.get(k)||0n)+s*v;if(q)z.set(k,q);else z.delete(k);}return z;}
function mult(x,y){let z=new Map();for(const [k,a] of x)for(const [j,b] of y){const q=(z.get(k+j)||0n)+a*b;if(q)z.set(k+j,q);else z.delete(k+j);}return z;}
function block(j){
 const A=Array.from({length:8},(_,i)=>i).filter(i=>{const k=3-pc(i);return j<=k&&j<=4-k;});
 return A.map(a=>A.map(b=>{
 if(a===b)return linear([[0,1+pc(a)],...var0.flatMap((k,i)=>a>>i&1?[]:[[k,1]])]);
 if(a&b||pc(a|b)<2)return new Map();
 const c=(-1)**(j+1)*choose(1+pc(a)-j,3-pc(b)-j);
 return linear([[pc(a|b)===3?0:var0[Math.log2(7^(a|b))],c]]);
 }));
}
function polyDet(M){const n=M.length, D=Array.from({length:2**n},()=>new Map());D[0]=one();
 for(let m=1;m<2**n;m++){const i=pc(m)-1;for(let j=0;j<n;j++)if(m>>j&1){
   const s=(-1n)**BigInt(pc(m>>(j+1)));D[m]=add(D[m],mult(D[m^(1<<j)],M[i][j]),s);
 }}return D.at(-1);
}
const es=[linear(var0.map(k=>[k,1])),linear([33,1025,1056].map(k=>[k,1])),linear([[1057,1]])];
function perp(P){
 let x=new Map(P), out=[];
 while(x.size){
  const deg=k=>(k%32+((k>>5)&31)+(k>>10)), lex=k=>1024*(k%32)+32*((k>>5)&31)+(k>>10);
  const k=[...x.keys()].sort((a,b)=>deg(b)-deg(a)||lex(b)-lex(a))[0],p=x.get(k);
  const [i,j,l]=[k%32,(k>>5)&31,k>>10];if(i<j||j<l)throw Error("not symmetric");
  let a=i-j,b=j-l,d=l;out.push([p.toString(),a,b,d]);
  let q=one();for(const [k,r] of [a,b,d].entries())for(let t=0;t<r;t++)q=mult(q,es[k]);
  x=add(x,q,-p);
 }return out;
}
const Ac=block(0).slice(1).map(a=>a.slice(1));

const expected=[
 [["24",0,1,1],["48",0,2,0],["32",1,0,1],["120",1,1,0],["-112",0,0,1]],
 [["40",0,0,2],["142",0,1,1],["88",0,2,0],["264",1,0,1],["258",1,1,0],["176",0,0,1],["144",2,0,0],["172",0,1,0],["192",1,0,0],["64",0,0,0]],
 [["6",0,1,0],["8",1,0,0],["8",0,0,0]]
];
for(let j=0;j<3;j++)if(JSON.stringify(perp(polyDet(j===0?Ac:block(j))))!==JSON.stringify(expected[j]))throw Error("symbolic determinant");
function physical(a,b,c){
 const M=Array.from({length:128},(_,i)=>i).filter(i=>pc(i)===3), n=M.length;
 const L=M.map(()=>Array(n).fill(0n)), w=[a,b,c,1n,1n,1n,1n];
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(M[i]&M[j])){
   const q=w[Math.log2(127^(M[i]|M[j]))];
   L[i][j]=L[j][i]=-q;L[i][i]+=q;L[j][j]+=q;
 }
 return L.slice(1).map(r=>r.slice(1));
}
function bareiss(A){
 let d=1n,t=1n;
 for(let k=0;k<A.length-1;k++){
  if(!A[k][k]){const m=A.findIndex((r,i)=>i>k&&r[k]);if(m<0)return 0n;[A[k],A[m]]=[A[m],A[k]];t=-t;}
  const e=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const h=e*A[i][j]-A[i][k]*A[k][j];if(h%d)throw Error("nonexact division");A[i][j]=h/d;
  }d=e;
 }
 return t*A.at(-1).at(-1);
}
function total(a,b,c){
 const x=a+b+c,y=a*b+a*c+b*c,z=a*b*c;
 const F0=3n*y*z+6n*y*y+4n*x*z+15n*x*y-14n*z;
 const F1=20n*z*z+71n*y*z+44n*y*y+132n*x*z+129n*x*y+88n*z+72n*x*x+86n*y+96n*x+32n;
 const F2=3n*y+4n*x+4n;
 return 64n*F0*F1**3n*F2**2n;
}
for(let a=0n;a<=3n;a++)for(let b=0n;b<=3n;b++)for(let c=0n;c<=3n;c++)
 if(bareiss(physical(a,b,c))!==total(a,b,c))throw Error([a,b,c]);
```
