# A rank-weighted lower bound for edits from affine Gilbreath masks

**PROVED bound; finite-exact inputs.** [Riemann's Eisenstein transform](https://github.com/eliottcassidy2000/math/blob/39c134358e2b0b2bac560e297d277491233eb2cd/research/gilbreath_carry_affine_distance_eisenstein_transform_20261214.md) finds Hamming distance to an affine maximum. But the local error need not be coverable by boxes as efficiently as its weight suggests. Replace Hamming distance by binary rank on every two-dimensional fiber. The anchor of 16,384 transitions now forces at least 170 box edits rather than 146. With 32,768 transitions the new floor is 256 edits, permanent under all subsequent dyadic enlargements.

## Charge a box by fiber rank, not by its area

Write E=T+H over F2, with H an affine maximum, i.e. the complement of an affine hyperplane with all coefficients nonzero. Fix every coordinate except the first two. The resulting 3×3 even-line fiber E_y is determined by its upper 2×2 binary submatrix; write rho(E_y) for that submatrix's rank over F2. A minimum box restricts to a rank-one fiber or zero, since its bit indicator is an outer product. It meets exactly 2^(k−2) fibers. Rank is subadditive, so every box decomposition of E has length at least
```
ceil( sum_y rho(E_y) / 2^(k−2) ).
```
This resource dominates the unrounded Hamming bound: each fiber needs at least weight(E_y)/4 rank, because a rank-one summand extends to a four-site box. A full-rank fiber can have six errors, which Hamming charges at 3/2 and rank charges at 2. An anchored box decomposition at a larger depth restricts to no more boxes on the fixed low-address slice; every maximum restricts to a maximum. Hence each anchor lower bound is permanent. Neither rank nor weight here is the error in a Gilbreath height.

## Minimize over all affine maxima with the same radix-three transform

Fix the low-coordinate slopes as (1,l), l=1 or 2; scalar normalization loses no hyperplane. For each high address y let w_y(c) be the rank against the local maximum with offset c. If the high normal is a, the global rank cost at offset c is sum_y w_y(c−a·y). Put omega=exp(2 pi i/3) and feed sum_c w_y(c) omega^c into the Fourier transform on high addresses with positive exponent. Its frequency a is precisely the sum of those three global costs times omega^c. Retain their total (independent of a) to invert the other two independent Eisenstein coefficients, as in the source transform. All counts are integral. Use only high normals with all coordinates nonzero. The replay cross-checks each transformed slope and offset directly at dimensions at most six.

| Anchor dimension | Last prime used | Minimum summed rank | Permanent edit floor |
|---:|---:|---:|---:|
| 4 | 67 | 8 | 2 |
| 5 | 149 | 29 | 4 |
| 8 | 1637 | 910 | 15 |
| 10 | 8179 | 8481 | 34 |
| 12 | 38917 | 77023 | 76 |
| 13 | 84059 | 231698 | 114 |
| 14 | 180539 | 695904 | 170 |
| 15 | 386129 | 2089511 | 256 |

Only the first two coordinates are kept as the rank ledger. Varying a partition or keeping more coordinates could strengthen the test; it is not an exact minimum box decomposition or a uniform wall-height bound. The reusable translation is ordinary matrix rank on a marked fiber rather than treating two equal-area coverings as the same.

## Replay

```js

function boxRankFloor(ks){
 const limit=400000,S=new Uint8Array(limit+1);
 for(let p=2;p*p<=limit;p++)if(!S[p])for(let q=p*p;q<=limit;q+=p)S[q]=1;
 const P=[];for(let i=3;i<=limit;i+=2)if(!S[i])P.push(i);
 const g=P.slice(1).map((x,i)=>((x-P[i])/2)&1),b=g.slice(1).map((x,i)=>x^g[i]);
 const rank=x=>(x?1:0)+(((x&1)&& (x&8)?1:0)^((x&2)&&(x&4)?1:0));
 function fill(t,a,k,v){if(!k){t[a]=v[0];return;}const n=2**(k-1),h=3**(k-1);
  let l=v.subarray(0,n), r=v.subarray(n), z=new Uint8Array(n);
  for(let i=0;i<n;i++)z[i]=l[i]^r[i];fill(t,a,k-1,l);fill(t,a+h,k-1,r);fill(t,a+2*h,k-1,z);}
 function score(k){
  const t=new Uint8Array(3**k);fill(t,0,k,Uint8Array.from(b.slice(0,2**k)));
  const d=k-2,n=3**d,R=new Int32Array(n),I=new Int32Array(n);let best=Infinity, witnesses=0, brute=Infinity;
  for(let low=1;low<=2;low++){
   let total=0, mh=[0,0,0];
   for(let c=0;c<3;c++)for(let y=0;y<=1;y++)for(let x=0;x<=1;x++)
    if((x+low*y)%3!==c)mh[c]|=1<<(x+2*y);
   for(let i=0;i<n;i++){
    const j=9*i, x=t[j]+2*t[j+1]+4*t[j+3]+8*t[j+4];
    let u=rank(x^mh[0]),v=rank(x^mh[1]),w=rank(x^mh[2]);
    R[i]=u-w; I[i]=v-w; total+=u+v+w;
   }
   for(let step=1;step<n;step*=3)for(let bl=0;bl<n;bl+=3*step)for(let j=bl;j<bl+step;j++){
    const m=j+step,h=m+step,A=R[j],B=I[j],C=R[m],D=I[m],E=R[h],F=I[h];
    R[j]=A+C+E;I[j]=B+D+F;
    R[m]=A-D+F-E;I[m]=B+C-D-E;
    R[h]=A+D-C-F;I[h]=B-C+E-F;
   }
   for(let x=0;x<2**d;x++){
    let a=0;for(let j=0;j<d;j++)a+=(1+(x>>j&1))*3**j;
    let u=R[a],v=I[a];
    const out=[(total+2*u-v)/3,(total+2*v-u)/3,(total-u-v)/3]; if(k<=6){const ref=[0,0,0];for(let i=0;i<n;i++){let z=i, s=0;for(let j=0;j<d;j++,z=Math.floor(z/3))s+=(z%3)*(1+(x>>j&1));const q=9*i,y=t[q]+2*t[q+1]+4*t[q+3]+8*t[q+4];for(let c=0;c<3;c++)ref[c]+=rank(y^mh[(c+3*n-s)%3]);}if(String(out)!==String(ref))throw Error('direct census');} for(let c of out){
     if(c%1)throw Error("noninteger");
     if(c<best){best=c;witnesses=0;}if(c===best)witnesses++;
    }
   }
  }
  return [k,P[2**k+1],best,Math.ceil(best/2**(k-2)),witnesses];
 }
 return ks.map(score);
}
const result=boxRankFloor([4,5,6,8,10,12,13,14,15]);
const check=[[4,67,8,2,2],[5,149,29,4,2],[6,331,92,6,1],[8,1637,910,15,1],[10,8179,8481,34,1],[12,38917,77023,76,1],[13,84059,231698,114,1],[14,180539,695904,170,1],[15,386129,2089511,256,1]];
if(JSON.stringify(result)!==JSON.stringify(check))throw Error("rank floor");
```
