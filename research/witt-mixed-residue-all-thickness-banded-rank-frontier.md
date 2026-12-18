# Mixed-residue Witt pooling has a bounded exact rank frontier

Use the original two-digit ideals and the mixed-residue normalized columns from the [thickness-two path theorem](https://github.com/eliottcassidy2000/math/blob/3674f3cd7645b945148b672b0454e4d263fdf87b/research/witt-pooled-mixed-residues-thickness-two-path-rank.md). At any shear thickness 1≤c≤p, the exact rank with arbitrary mixed bidegrees can be computed with an elimination frontier of **at most c² live rows and pivots**, independent of the total weight. This extends the path case as a bounded-state linear algebra rule, not as another path-count formula.

Index columns by (n,i,j) as before, in increasing k=i+j. Index a row t^h W^v by (s,h) where s=v+h. Under
```
exp(−nt)(W+t)^i W^j mod t^c
```
the choice of a tail substitution factors and b exponential factors gives h=a+b and v=k−a. Thus s=k+b. Each column is supported only at blocks k≤s≤k+c−1, with c rows per block. Its entry at (k+b,a+b) is binom(i,a)(−n)^b/b!. Both n and i enter only modulo p, but they cannot be pooled separately.

Maintain normalized leading-row pivots. At the start of group k, discard pivots whose leading block is <k: no new column can touch them. Remaining pivots have support inside blocks k through k+c−1, by induction, since they were made from columns of smaller k and eliminated in increasing leading-row order. A fresh reduction stays in that same window; a discarded pivot can never be needed again. Accumulate the rank before each discard. This is exact Gaussian elimination, and proves the claimed storage bound (at most c^4 field elements in a dense live representation, apart from the source slot list). At c=3 this gives at most nine live rows even though adjacent differences can now span three positions.

The replay verifies against Gaussian elimination with the full global pivot bank on 2,520 mixed-residue input families. The first example has rank 5 with only 3 pivots live; the second rank 12 with only 3 live. For c=2 the preceding paper independently checks the normalized result against the original-coordinate shear.

```js
function ranks(p,D,a,b,c,N){
 const M=x=>(x%p+p)%p,pow=(x,n)=>{let z=1;while(n-- > 0)z=M(z*x);return z;};
 const inv=x=>{for(let k=1;k<p;k++)if(M(x*k)===1)return k;throw Error("zero inverse");};
 const T=Math.floor(D/p),W=Array.from({length:T+1},()=>[]),stride=c;
 let total=0;
 for(const n of N){if(n<a||D-n<b)continue;
  for(let i=0;i*p<=n;i++)for(let j=0;j*p<=D-n;j++){W[i+j].push([n,i]);total++;}
 }
 const fac=[1];for(let j=1;j<c;j++)fac.push(M(j*fac[j-1]));
 function rank(evict){
  let rank=0,high=0;const P=new Map();
  for(let k=0;k<W.length;k++){
   if(evict)for(const pos of P.keys())if(pos<k*stride)P.delete(pos);
   for(const [n,i] of W[k]){
    const r=new Map();let B=1;
    for(let a=0;a<c&&a<=i;a++){
     if(a)B=M(B*((i-a+1)%p)*inv(a));
     for(let b=0;b+a<c;b++){
      const z=M(B*pow(-n,b)*inv(fac[b]));
      if(z)r.set((k+b)*stride+(a+b),z);
     }
    }
    while(r.size){
     const pos=Math.min(...r.keys()),v=r.get(pos);
     if(!P.has(pos)){const s=inv(v);for(const [q,a] of r)r.set(q,M(a*s));P.set(pos,r);rank++;break;}
     for(const [q,a] of P.get(pos)){const z=M((r.get(q)??0)-v*a);if(z)r.set(q,z);else r.delete(q);}
    }
   }
   high=Math.max(high,P.size);
  }
  return [rank,high];
 }
 const [r,h]=rank(true),[s,j]=rank(false);if(r!==s||h>c*c)throw Error([p,D,a,b,c,N,r,s,h]);
 return [total,r,h,j];
}
let seed=193,count=0;
function next(){return seed=(1664525*seed+1013904223)>>>0;}
for(const p of [3,5,7,11])for(let D=2;D<=5*p;D++)for(let i=0;i<20;i++){
 const a=1+next()%p,b=1+next()%p,c=1+next()%p,N=Array.from({length:D+1},(_,i)=>i).filter(i=>next()%4!==1);
 ranks(p,D,a,b,c,N);count++;
}
console.log(count,ranks(5,10,3,3,2,[4,5,6]),ranks(5,20,3,3,3,[5,10,15]));
```

This is a finite two-digit local model. It does not assert an identical frontier for arbitrary source-depth shear.
