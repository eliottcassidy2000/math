# Whole-token observations on twisted Frobenius grids compress to lower ideals

2026-12-12. The [shared-return dimension law](fermat_joint_frobenius_return_phase_dimension_20261212.md) counts compatible phases without specifying which physical slots to mark. The following gives the entire projection structure on those slots and reduces the exact fixed-budget design problem to weighted lower ideals. It complements [Hadamard's derived transport](https://github.com/eliottcassidy2000/math/commit/190522815be37f7fa86c22efd9e808201b171225): we study spatial observation, not the maps on homology.

## From difference-basis slots to actual positions

Use the preceding notation: periods N_j=p^m_j, k_j=a_j N_j+b_j, surviving coefficient field E=F_(q^(gℓ)), shared nilpotent coefficient operator t=σ^g−1, and direction cap L_j(i)=s_j(a_j+1_(i<b_j)). At a marked origin define the Newton coefficients

    u_i = [(S_1−1)^i_1 ⋯ (S_r−1)^i_r w]_origin,
    0≤i_j<N_j.

The original physical values are

    w_z = Σ_i (∏_j binom(z_j,i_j)) u_i.

All z_j are in the original no-wrap window, so this is the usual invertible triangular binomial change with no hidden twist. To impose the j-th recurrence, apply every bounded Newton read to (S_j−1)^k_j w. Reduce powers using (S_j−1)^N_j=T_j. In residue i_j, the first resulting coefficient factor is T_j^a_j when i_j≥b_j and T_j^(a_j+1) otherwise. Thus, as independent variables, the u_i vary over exactly ker(t^H(i)), where

    H(i) = min(ℓ,L_1(i_1),…,L_r(i_r)).

Choose once an F_(q^g) basis e_1,…,e_ℓ of E whose successive prefixes span ker t^h. In this basis every physical position splits into ℓ scalar coordinates. At height h the scalar code is exactly

    C(N_1,A_1(h)) ⊗ ⋯ ⊗ C(N_r,A_r(h)),

where A_j(h)=#{i:L_j(i)≥h}. The reason is that allowed i at height h form a product of initial degree intervals, and each corresponding one-axis Newton column is binomial(z_j,i_j). For i<N_j this is periodic under z_j↦z_j+N_j modulo p (compare coefficients of (1+u)^(z_j+N_j)); the difference identity and the one-axis dimension identify the scalar span with C(N_j,A_j(h)). This proves a direct sum of tensor products **on physical sites**, not just equality of total dimensions. It preserves projections onto any specified subset of whole tokens.

## The exact compression theorem

In each coordinate place physical indices in base-p digit-reversal order, as in the [one-axis optimum](fermat_digit_reversal_optimal_phase_checks_generalized_weights_20261212.md). Call a mask a lower ideal if it contains every coordinatewise earlier position of each of its positions in this order.

For any budget s one may achieve the best whole-token constraint rank by a lower ideal, and its exact maximal value over the **original** K-alphabet is

    d s − g min_(lower ideals M of size s) Σ_(z∈M) H(z).     (1)

The natural physical indices z go into H, not their displayed order indices. If one charges only for information relative to the surviving coefficient alphabet E, replace d by gℓ in the first term. If the budget fixes s_j positions on each axis and requires a Cartesian product, take the digit-reversal prefix of length s_j on each axis; this minimizes all scalar projection ranks simultaneously.

### Why a fiber compression does not increase rank

Fix a direction and a height. Each fiber (indices in this direction, all other coordinates fixed) contributes a subspace U_y tensored with one fixed evaluation vector v_y of the other directions. The full projection rank is the dimension of the sum of those U_y⊗v_y.

Replacing arbitrary U_y of given dimensions by the corresponding prefixes of one common flag cannot increase the dimension of that sum. To prove it, work over an infinite field extension (which does not change ranks). Choose a generic common basis such that projection onto the first dim U_y coordinates is invertible on each U_y; finitely many nonvanishing determinants can be satisfied at once. Then scale coordinate i by λ^i. For λ≠0 the total dimension is unchanged. A basis of each U_y with identity in its first dim U_y columns, after dividing each vector by its leading power of λ, tends at λ=0 to the corresponding coordinate prefix. Rank cannot rise under this specialization. This proves the flag claim.

Now compress each fiber to the equally large digit-reversal prefix. The one-axis theorem minimizes its evaluation rank at every scalar order, and all such prefix row spans form a nested flag. Hence the new dimension is no larger than in the flag claim, at each height simultaneously. Repeating along all directions terminates at a lower ideal: whenever a compression changes a fiber it strictly decreases the sum of the digit-reversal position indices over the mask. This is a simultaneous compression of a whole nested family of product codes, not an assertion that one scalar code determines the whole grid (see [product-code weight hierarchy context](https://www.sciencedirect.com/science/article/pii/S0166218X02004493)).

### Rank becomes a literal weighted count on lower ideals

At height h, a one-axis row first adds rank exactly when its physical coordinate z_j satisfies z_j<A_j(h), by the digit-reversal increment law. Every other row is in the span of earlier such rows. For a lower ideal of tensor rows, substitute these earlier pivots in each coordinate. All resulting tensor pivots are still in the mask, and are mutually independent. Thus rank at this height is the number of selected positions with z_j<A_j(h) for all j. Summing the heights gives Σ_(z∈M) H(z) over F_(q^g). This proves (1). In two directions, one can optimize via a row-prefix-length dynamic program: enumerate nonincreasing lengths of the row prefixes, keeping their total size and the accumulated row-prefix weight.

## An exact six-site loss from insisting on a rectangle

On a 4×4 grid over F4 relative to F2, take both returns equal to σ, both difference orders 7. A whole token has two F2 bits. The first height is full on the 4×4 grid and the second has axis order 3 in each direction. In digit-reversal coordinates, every cell has weight 1 and the leading 3×3 square has one extra unit.

At budget six any Cartesian mask is 2×3 or 3×2 and has rank 12 (no checks). A lower ideal of row lengths (4,2) has rank 11 and hence one check. Enumerating the seven lower ideals of size six shows this is optimal over arbitrary masks, not just among rectangles. The replay checks all 8,008 six-site masks, both single-axis compressions, and 475 whole-token projections against literal wrapped-shift elimination across characteristics two, three, and five. The weighted compression is finite linear algebra, not a result about the actual absolute shtuka.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(x,p)=>(x%p+p)%p;
function powpart(p,n){let t=1;while(n%p===0){n/=p;t*=p;}return t;}
function formula(p,d,n,c,k){
 const ell=powpart(p,d),g=c.reduce(gcd,d/ell);
 let sum=0;
 for(let h=1;h<=ell;h++){
  let z=1;
  for(let j=0;j<n.length;j++){
   const s=c[j]?Math.min(ell,powpart(p,c[j])):ell,a=Math.floor(k[j]/n[j]);
   z*=h<=s*a?n[j]:h<=s*(a+1)?k[j]%n[j]:0;
  }
  sum+=z;
 }
 return sum*g;
}
function literal(p,d,N,c,k,mask=0){
 let size=1;const strides=N.map(n=>{size*=n;return size/n;}),D=size*d,B=Array(D).fill(null);let rank=0;
 for(let i=0;i<size;i++)if(mask>>i&1)for(let b=0;b<d;b++){const z=i*d+b;B[z]=[[z,1]];rank++;}
 const inverse=Array.from({length:p},(_,a)=>Array.from({length:p},(_,b)=>b).find(b=>a*b%p===1));
 for(let j=0;j<N.length;j++){
  let tap=[1];
  for(let v=0;v<k[j];v++){
   const next=Array(tap.length+1).fill(0);
   tap.forEach((x,i)=>{next[i]=mod(next[i]-x,p);next[i+1]=mod(next[i+1]+x,p);});tap=next;
  }
  tap=tap.map((v,h)=>[v,h]).filter(t=>t[0]);
  for(let pos=0;pos<size;pos++)for(let b=0;b<d;b++){
   const i=Math.floor(pos/strides[j])%N[j],row=new Uint8Array(D);
   for(const [v,h] of tap){
    const wraps=Math.floor((i+h)/N[j]),z=(pos+((i+h)%N[j]-i)*strides[j])*d+mod(b-c[j]*wraps,d);
    row[z]=mod(row[z]+v,p);
   }
   for(let x=0;x<D;x++)if(row[x]){
    if(B[x]){
     const a=row[x];for(const [z,w] of B[x])row[z]=mod(row[z]-a*w,p);
    }else{
     const a=inverse[row[x]];B[x]=[];
     for(let z=x;z<D;z++)if(row[z])B[x].push([z,row[z]*a%p]);
     if(++rank===D)return 0;break;
    }
   }
  }
 }
 return D-rank;
}

function rank(p,rows,W){
 const B=Array(W).fill(null);let k=0;
 for(const row of rows)for(let i=0;i<W;i++)if(row[i]){
  if(!B[i]){const z=Array.from({length:p},(_,j)=>j).find(j=>j*row[i]%p===1);
   B[i]=row.map(t=>t*z%p);k++;break;}
  const z=row[i];for(let j=i;j<W;j++)row[j]=mod(row[j]-z*B[i][j],p);
 }
 return k;
}
const ch=(n,k)=>{if(k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n+1-i)/i;return r;};
const rev=(p,n,i)=>{let r=0;while(n>1){r=r*p+i%p;i=Math.floor(i/p);n/=p;}return r;};
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function prepare(p,d,N,r,k){
 const ell=powpart(p,d),g=r.reduce(gcd,d/ell),s=r.map(u=>u?Math.min(ell,powpart(p,u)):ell);
 const cap=(j,i)=>s[j]*(Math.floor(k[j]/N[j])+(i<k[j]%N[j]?1:0));
 const [a,b]=N,coords=Array.from({length:a*b},(_,z)=>[z%a,Math.floor(z/a)]);
 const height=coords.map(([x,y])=>Math.min(ell,cap(0,x),cap(1,y)));
 const rows=Array.from({length:ell},(_,j)=>{
  const columns=coords.filter((_,t)=>height[t]>j);
  return coords.map(([x,y])=>columns.map(([u,v])=>ch(x,u)*ch(y,v)%p));
 });
 return {height,project:mask=>g*rows.reduce((sum,V)=>sum+rank(p,V.filter((_,i)=>mask>>i&1).map(r=>r.slice()),V[0].length),0),g};
}
function compress(p,[a,b],mask,axis){
 let out=0;
 if(axis===0)for(let y=0;y<b;y++){
  let cnt=0;for(let x=0;x<a;x++)if(mask>>(x+a*y)&1)cnt++;
  for(let x=0;x<cnt;x++)out|=1<<(rev(p,a,x)+a*y);
 }else for(let x=0;x<a;x++){
  let cnt=0;for(let y=0;y<b;y++)if(mask>>(x+a*y)&1)cnt++;
  for(let y=0;y<cnt;y++)out|=1<<(x+a*rev(p,b,y));
 }
 return out;
}
let seed=137331,rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%n;let projections=0;
for(const [p,d,N] of [[2,4,[4,2]],[2,6,[2,4]],[3,6,[3,3]],[5,5,[5,1]],[2,8,[4,4]]]){
 for(let t=0;t<95;t++){
  const r=N.map(()=>rnd(2*d+1)),k=N.map(n=>rnd(4*n+1)),mask=rnd(1<<(N[0]*N[1]));
  const z=prepare(p,d,N,r,k),dim=formula(p,d,N,r,k);
  const expect=dim-literal(p,d,N,r,k,mask);
  if(expect!==z.project(mask))throw Error(JSON.stringify({p,d,N,r,k,mask,expect,actual:z.project(mask)}));
  projections++;
 }
}
const [p,d,N,r,k]=[2,2,[4,4],[1,1],[7,7]],z=prepare(p,d,N,r,k);
let all=0,compressed=0,ideal=0,best=0,rect=0;
for(let m=0;m<(1<<16);m++)if(pc(m)===6){
 const a=compress(p,N,m,0),b=compress(p,N,m,1),R=z.project(m);
 if(z.project(a)>R||z.project(b)>R)throw Error("compression failed");
 let cntx=0,cnty=0;
 for(let i=0;i<4;i++){if(m&(0x1111<<i))cntx++;if(m&(15<<(4*i)))cnty++;}
 best=Math.max(best,12-R);if(cntx*cnty===6)rect=Math.max(rect,12-R);all++;compressed+=2;
 if(a===m&&b===m){
  const u=z.height.reduce((s,v,i)=>s+((m>>i&1)?v:0),0)*z.g;if(u!==R)throw Error("weight");
  ideal++;
 }
}
console.log({projections,all,compressed,ideal,best,rect});

```
