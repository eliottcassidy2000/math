# One cubic mark: exact dyadic plateau counter spectrum and a prime seam it certifies

Extend [Lagrange's quadratic rank screen](https://github.com/eliottcassidy2000/math/blob/05273ea2bfa65cadda89cf3518081f0214d27f6f/research/lagrange-gilbreath-dyadic-plateau-quadratic-rank-screen.md). In the left live register of a 2^m plateau, allow exactly one occupied address omitting three bits and any addresses omitting at most two; forbid larger omissions. The right live polynomial is then one cubic monomial plus an arbitrary quadratic, because the lower monomials in the translated variables 1+x can be absorbed triangularly. Let W be its right-counter weight.

## Exact all-dimension menu

Put k=m−3 and let y be the three marked cubic variables. For each 0<=2r<=k, put q=k−2r. The possible imbalances 2^m−2W are 2^(k−r) times the following menus, with an independent sign:
```
c = 0: magnitudes 2,6
c = 1: magnitudes 0,2,4
c = 2: magnitudes 0,2
c = 3: magnitude 1
```
Use only 0<=c<=min(3,q); also allow zero if q>0. Take the union over r. For m=4 this gives W in {2,4,6,8,10,12,14}; for m=5 it gives {4,8,10,12,14,16,18,20,22,24,28}. These are exact, not just interval or divisibility constraints.

**Proof.** For fixed y, the quadratic part in the remaining k variables z has a single alternating form of rank 2r, independent of y. Its Walsh sum is zero unless the linear restriction on the radical vanishes. Those conditions are affine-linear in y, so the active slices form either an empty set (possible iff q>0) or an affine subspace S of codimension c<=q. On active slices completing the square gives absolute Walsh sum 2^(k−r). The sign after completing the square is quadratic in y: the shift that removes the linear part on the nondegenerate quotient depends affinely on y. The initial quadratic in y can supply an arbitrary additional quadratic on S. The cubic monomial flips just the slice y=(1,1,1). On all of F_2^3 a quadratic has even weight and all four odd weights are possible after flipping that one point (equivalently the degree-at-most-two polynomials are exactly the even truth tables). On a proper affine S of dimension at most two every truth table is quadratic, so flipping or not flipping that point leaves the full menu on S. Any S of allowed codimension is realized by choosing independent linear pairings of y with c radical directions, including constants. This proves sharpness and gives the table.

## Actual boundary test

On consecutive primes 14303 through 14537, at normalized depth six the named row is
```
1 | 0,0,0,0,1,1,0,1,0,0,1,1,0,0,0,0 | 3 .
```
The left live transform has six marks and exactly one of codimension three. The left exterior therefore finishes at 1. The right counter is even and actually 8, but **any** of the seven allowed even counts 2,...,14 makes the right exterior finish at 1. Thus the joint apex is forced to 0 without reading the full right count. Parity alone would admit right count zero and apex 2. This is an interior consecutive-prime seam, not a failure or a proof at the prime-2 wall.

There is a direct route from coarse data once a binary cap is certified: inside a known {0,1} plateau every bit is fixed by the original top Pascal parity, so the omission promise can be checked from that parity without an exact height read. For a known {0,h} plateau with odd h the same applies. For even h, ordinary parity alone loses both values. Nothing here proves that the required plateaux recur.

Three inputs: [the causal sunflower pulse budget](https://github.com/eliottcassidy2000/math/commit/de000f35478c57a9c0798244497d5af4ba3d6a47) counts overlaps using the named missing bits; [the curried boundary fault metric](https://github.com/eliottcassidy2000/abstract-structures/commit/b08e862aca7e69475098657a38497805db40b944) distinguishes a missing bit from a wrong seam; the [marked binary matrix-halves dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/1257b9bddb7f95a8e8a96d6a970c09b2f790668b) preserves the named cross-block frame, here the mixed y-versus-radical linear map. This uses the quadratic pulse rank atlas directly.

Exact spectra checked by Gray-code enumeration of every quadratic perturbation in three, four and five variables:
```js
function menu(m){
 const k=m-3,N=2**m,W=new Set;
 for(let r=0;2*r<=k;r++){const scale=2**(k-r);
 const parts=[[2,6],[0,2,4],[0,2],[1]];
 for(let c=0;c<=Math.min(3,k-2*r);c++)for(const j of parts[c])for(const s of [-1,1])W.add((N-s*j*scale)/2);
 if(k-2*r>0)W.add(N/2);}
 return [...W].sort((a,b)=>a-b);
}
function brute(m){
 const masks=[];for(let s=0;s<1<<m;s++){if(s!==7&&(s.toString(2).match(/1/g)||[]).length>2)continue;let v=0n;for(let i=0;i<1<<m;i++)if((i&s)===s)v|=1n<<BigInt(i);masks.push([s,v]);}
 const cube=masks.find(a=>a[0]===7)[1], low=masks.filter(a=>a[0]!==7).map(a=>a[1]);
 let H=new Set,q=cube;
 for(let i=0;i<1<<low.length;i++){if(i)q^=low[31-Math.clz32(i&-i)];let n=0;for(let z=q;z;z&=z-1n)n++;H.add(n);}
 const h=[...H].sort((a,b)=>a-b);
 if(h.join()!==menu(m).join())throw Error([m,h,menu(m)]);
 return [m,1<<low.length,h];
}
console.log([3,4,5].map(brute));
```

Independent prime sieve and the facing-transform witness scan:
```js
const N=250000,F=new Uint8Array(N);for(let d=2;d*d<N;d++)if(!F[d])for(let q=d*d;q<N;q+=d)F[q]=1;
const p=Array.from({length:N},(_,i)=>i).filter(i=>i>=3&&!F[i]);let a=p.slice(1).map((v,i)=>(v-p[i])/2);
const pc=i=>{let k=0;for(;i;i&=i-1)k++;return k};
const fold=(z,h,k)=>{const q=Math.floor(z/h),e=z%h;return k<q?z-h*k:(k-q)%2?h-e:e};
function menu(m){
 const k=m-3,N=2**m,W=new Set;
 for(let r=0;2*r<=k;r++){const scale=2**(k-r);
 const parts=[[2,6],[0,2,4],[0,2],[1]];
 for(let c=0;c<=Math.min(3,k-2*r);c++)for(const j of parts[c])for(const s of [-1,1])W.add((N-s*j*scale)/2);
 if(k-2*r>0)W.add(N/2);}
 return [...W].sort((a,b)=>a-b);
}
const found={},cnt={};
for(let r=0;r<=42;r++){
 for(const m of [4,5,6]){
  const n=2**m,allowed=menu(m);
  for(let i=0;i+n+1<a.length;i++){
   const z=a[i],w=a[i+n+1];if(!z||!w)continue;
   const b=a.slice(i+1,i+n+1),h=Math.max(...b);if(!h||w<=h||b.some(v=>v!==0&&v!==h))continue;
   const U=b.map(x=>x/h),V=U.slice().reverse();
   for(let x=1;x<n;x*=2)for(let j=0;j<n;j++)if(j&x){U[j]^=U[j^x];V[j]^=V[j^x];}
   const sharp=U.map((v,j)=>[v,m-pc(j)]).filter(([v,k])=>v&&k>=3);
   if(sharp.length!==1||sharp[0][1]!==3)continue;
   const A=U.reduce((x,y)=>x+y,0),B=V.reduce((x,y)=>x+y,0),l=fold(z,h,A),apex=Math.abs(l-fold(w,h,B));
   if(!allowed.includes(B))throw Error("menu");
   const full=Array.from({length:n+1},(_,i)=>i).filter(i=>(i&1)===(B&1));const poss=allowed.map(i=>Math.abs(l-fold(w,h,i)));const any=full.map(i=>Math.abs(l-fold(w,h,i)));
   const tag=String(m);cnt[tag]=(cnt[tag]||0)+1;
   if(Math.max(...poss)<Math.max(...any)&&!found[tag])found[tag]={r,m,p0:p[i],end:p[i+r+n+2],z,w,h,b,A,B,l,apex,poss:[...new Set(poss)].sort((a,b)=>a-b),any:[...new Set(any)].sort((a,b)=>a-b),allowed};
  }
 }
 a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
}
console.log({menus:[3,4,5,6,7,8].map(m=>[m,menu(m)]),cnt,found});
```
