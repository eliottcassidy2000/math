# Actual prime chambers with unit-wheel ghosts at 5, 7 and 11

The [saturated wheel test](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md) gave actual examples at 2 and 3; [the synthetic unit ghosts](https://github.com/eliottcassidy2000/math/blob/b8f4de4289e530fa35889e68ac7eefcbc1dcb146/research/weil_gilbreath_fold_chamber_saturated_residue_dickson_lift.md) include 5 and 7. A finite prime scan now gives actual consecutive-prime chambers with this defect at **5, 7 and 11**. Every packet below is actual; a ghost is an alternate unit-residue word in that chamber, not a claimed prime realization.

| modulus | actual first prime | actual last prime | half-gaps | all unit words passing raw ties | passing saturated ties |
|---|---:|---:|---:|---:|---:|
| 5 | 904619 | 904693 | 10 | 256 | 48 |
| 7 | 490313 | 490519 | 12 | 2298 | 324 |
| 11 | 163477 | 163633 | 13 | 40160 | 3550 |

These are witnesses, not claims of minimal width or earliest starts. Every count includes the choice of starting unit residue modulo the displayed odd prime. For example the mod-11 chamber accepts a full 36,610 false unit words at its first digit if the tie rows are reduced without dividing. The units are for the raw prime labels, reconstructed from the half-gap residue vector using increments 2h_i.

## Exact rank and witness certificates

Generate the integer equality rows A of each actual sign chamber as in the earlier note: a nonzero comparison multiplies its linear difference by its sign; a tie records that difference and outputs the zero form. Omit identically zero rows. The row counts are 7, 9 and 10, respectively; each has full rational rank, as confirmed by full rank modulo 101. After reduction modulo p, each loses **one** rank. The displayed combination of rows divided by p supplies the missing constraint: after adding it the rank is again 7, 9 or 10. Since the saturated row lattice is primitive, its reduction has the full rational rank, so these additional rows give the **entire** saturated test at each marked prime.

```
p    coefficients c on the ordered equality rows
5    0 0 0 2 1 2 1
7    0 0 0 0 3 2 6 6 1
11   0 0 0 6 2 3 8 6 5 1

p    one false half-gap word u                                starting residue
5    3 4 0 4 2 2 1 0 0 0                                     2
7    0 5 0 2 5 4 1 2 2 1 0 0                                 2
11   0 0 0 4 3 5 10 10 1 0 0 0 0                             1
```

At p=11 the divided row is (0,0,1,−1,4,−4,0,0,0,−2,3,−1,0); its dot product with the displayed ghost is −12, nonzero mod 11. The raw combination is eleven times that row, hence the raw reduction misses it.

## Replay

The reconstruction, rank tests, and counts need only short trial divisions and at most p^4 kernel vectors. No performance assumption about the sieve enters verification of these packets.

```js
const tests=[
 [5,904619,904693,[4,3,2,3,9,1,2,6,1,6],[0,0,0,2,1,2,1],[3,4,0,4,2,2,1,0,0,0],2,256,48],
 [7,490313,490519,[13,14,13,12,2,16,3,2,9,6,3,10],[0,0,0,0,3,2,6,6,1],[0,5,0,2,5,4,1,2,2,1,0,0],2,2298,324],
 [11,163477,163633,[2,1,2,15,13,9,3,3,14,6,4,3,3],[0,0,0,6,2,3,8,6,5,1],[0,0,0,4,3,5,10,10,1,0,0,0,0],1,40160,3550]
];
const md=(z,p)=>((z%p)+p)%p,dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
function kern(B,p,n){
 let A=B.map(row=>row.map(x=>md(x,p))),J=[],h=0;
 for(let j=0;j<n&&h<A.length;j++){
  let i=h;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[i],A[h]]=[A[h],A[i]];
  let u=1;while(md(u*A[h][j],p)!==1)u++;
  A[h]=A[h].map(x=>md(x*u,p));
  for(let k=0;k<A.length;k++)if(k!==h&&A[k][j]){
   const w=A[k][j];A[k]=A[k].map((x,i)=>md(x-w*A[h][i],p));
  }
  J.push(j);h++;
 }
 return Array.from({length:n},(_,i)=>i).filter(i=>!J.includes(i)).map(i=>{
  let v=Array(n).fill(0);v[i]=1;J.forEach((j,t)=>v[j]=md(-A[t][i],p));return v;
 });
}
function rows(x){
 let A=x.map((_,i)=>x.map((_,j)=>+(i===j))),Z=[];
 while(x.length>1){
  let V=[],F=[];
  for(let i=0;i+1<x.length;i++){
   const v=x[i+1]-x[i],b=A[i].map((a,j)=>A[i+1][j]-a);
   if(!v&&b.some(Boolean))Z.push(b);
   V.push(Math.abs(v));F.push(b.map(y=>y*Math.sign(v)));
  }
  x=V;A=F;
 }
 return Z;
}
for(const [p,L,R,h,c,g,b0,raw,trueN] of tests){
 let pp=[];for(let x=L;x<=R;x+=2){
  let ok=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){ok=false;break;}
  if(ok)pp.push(x);
 }
 if(pp[0]!==L||pp.at(-1)!==R||pp.slice(1).map((x,i)=>(x-pp[i])/2).join()!==h.join())throw Error("packet");
 const A=rows(h),n=h.length,v=h.map((_,i)=>dot(c,A.map(a=>a[i])));
 if(v.some(x=>x%p))throw Error("division");
 const b=v.map(x=>x/p),K=kern(A,p,n);
 if(n-kern(A,101,n).length!==A.length||n-K.length!==A.length-1||
    n-kern([...A,b],p,n).length!==A.length)throw Error("rank");
 if(A.some(a=>dot(a,g)%p)||! (dot(b,g)%p))throw Error("ghost");
 let q=b0;for(const x of g){q=md(q+2*x,p);if(!q)throw Error("unit");}
 let n0=0,n1=0;
 for(let t=0;t<p**K.length;t++){
  let u=t,x=Array(n).fill(0);
  for(const a of K){const w=u%p;u=Math.floor(u/p);for(let i=0;i<n;i++)x[i]+=w*a[i];}
  let r=0,blocked=new Set([0]);
  for(let g of x){r=md(r-2*g,p);blocked.add(r);}
  const free=p-blocked.size;n0+=free;if(! (dot(b,x)%p))n1+=free;
 }
 if(n0!==raw||n1!==trueN)throw Error({p,n0,n1});
}
```

These are exact local arithmetic obstructions at greater depth. They do not give a uniform cutoff for hot cells or for long odd-prime divisibility runs.
