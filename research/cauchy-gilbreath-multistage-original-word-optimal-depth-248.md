# Earliest-depth planning certifies 248 capped appends at 299,903

At the actual prime prefix ending at 299,903, **every** sequence of 248 appended half-gaps in [0,64] has all 248 successive apices binary. This strengthens the [191-stage original-word certificate](./riemann-gilbreath-multistage-parity-reserve-191-appends.md) and uses the [linear-time folded-period minimizer](https://github.com/eliottcassidy2000/abstract-structures/blob/45029df2b68d88129234201d866407a0dd70194f/abstract-concepts/gilbreath-nondyadic-ordered-pulse-reserve-min-plus.md). The improvement comes from optimizing the *depth of renewal*, rather than taking the largest next batch the remaining suffix can afford.

One witnessing schedule is 7, 15, 15, 1, then fourteen batches of 15. It cools the 128th edge by depth 12,401, the 233rd by depth 24,311, and the last batch by depth 26,126. The last depth lies beyond the original edge (25,987 cells) but still inside the edge after 233 appends. That final transition only certifies the apices; it does not start another renewal from beyond the address range of the original edge.

## Why a single depth is enough for each batch count

Suppose t edges have cooled simultaneously at depth d and the old-word relation still applies from there to the end of the original edge. Precompute one particular t-fold binary inverse v of the entire old suffix; this is a reference solution, not a guessed future edge. The actual edge on the cooled interval equals v plus a solution of the homogeneous t-fold recurrence. That solution extends backward and forward because both the first and last coefficients are one. Its period divides M, the next power of two at least t. Thus the least ones in any proposed interval [d,e) are obtained by counting the reference 0s and 1s at the M absolute residues and minimizing over the same folded-period kernel.

The kernel minimization uses two halves of length M/2. If t<M/2, the halves agree and their corresponding costs add. Otherwise, minimize the pair cost for each prescribed XOR, and constrain the XOR word by the kernel of order t−M/2. The recursion ends with the zero word when t=0 or with all choices independent at full order. This is the folded-period method, with residue counts for each prefix read supplied in O(M) from strided prefix sums.

For a proposed next batch h, find the earliest e such that the exact lower count on [d,e) reaches the known strict pulse price C(h). Then every intermediate apex in that batch is binary. Earlier d only helps: it adds nonnegative costs for every admissible phase, and the homogeneous phase family is the same because recurrence solutions can always be extended backward. Consequently for each number t of completed appends, it suffices to retain the smallest certified common depth. The replay tries eligible outgoing batches from each such state. It establishes the displayed schedule and certificate, not that 249 could fail.

```javascript
const X=300000, A=new Uint8Array(X+1), P=[];
for(let p=2;p<=X;p++)if(!A[p]){
  if(p>2)P.push(p);
  for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const B=new Uint16Array(P.length);
let n=0,D=0,maxGap=0;
for(;P[n]!==299903;n++){
  let c=(P[n+1]-P[n])/2; D=0;maxGap=Math.max(maxGap,c);
  for(let j=0;j<=n;j++){
    const a=c;c=Math.abs(c-B[j]);B[j]=a;
    if(a>1)D=j+1;
  }
}

const C=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;
function mincost(M,k,a,b){
 if(k===0){let s=0;for(const x of a)s+=x;return s;}
 if(k===M){let s=0;for(let i=0;i<M;i++)s+=Math.min(a[i],b[i]);return s;}
 const h=M/2,c=new Int32Array(h),d=new Int32Array(h);
 for(let j=0;j<h;j++){
    c[j]=Math.min(a[j]+a[j+h],b[j]+b[j+h]);
    d[j]=Math.min(a[j]+b[j+h],b[j]+a[j+h]);
 }
 if(k>=h)return mincost(h,k-h,c,d);
 for(let j=0;j<h;j++){c[j]=a[j]+a[j+h];d[j]=b[j]+b[j+h];}
 return mincost(h,k,c,d);
}
function track(v,k){
 const M=2**Math.ceil(Math.log2(Math.max(1,k))), L=v.length;
 const cum=new Int32Array(L);
 for(let i=0;i<L;i++)cum[i]=(i>=M?cum[i-M]:0)+v[i];
 return function(d,e){
   if(k===0)return (e?cum[e-1]:0)-(d?cum[d-1]:0);
   const a=new Int32Array(M),b=new Int32Array(M);
   for(let r=0;r<M;r++){
     const last=e-1-((e-1-r+M)%M); if(last<d)continue;
     const prev=d-1-((d-1-r+M)%M), len=(last-prev)/M;
     a[r]=cum[last]-(prev>=0?cum[prev]:0);b[r]=len-a[r];
   }
   return mincost(M,k,a,b);
 };
}
const limit=340,d=Array(limit+1).fill(Infinity), from=Array(limit+1);d[0]=0;
let v=Uint8Array.from(B.slice(D,n)),n0=v.length,best=0;
for(let t=0;t<limit;t++){
 if(d[t]<=n0){
  const R=track(v,t), w=R(d[t],v.length);
  for(let k=1;t+k<=limit&&C(k)<=w;k++){
   let a=d[t],b=v.length;
   while(b-a>1){const m=(a+b)>>1;if(R(d[t],m)<C(k))a=m;else b=m;}
   if(b<d[t+k]){d[t+k]=b;from[t+k]=t;best=Math.max(best,t+k);}
  }
 }
 const x=new Uint8Array(v.length+1);
 for(let i=0;i<v.length;i++)x[i+1]=x[i]^v[i];
 v=x;
}
let path=[];for(let t=best;t;t=from[t]) path.push([t,from[t],d[t]+D]);
path.reverse();if(best!==248||d[248]+D!==26126)throw Error(JSON.stringify({best,path}));
console.log({best,path,D,n0});

```

The seed-code minimum prices the guard under arbitrary binary boundary phases; the actual prime stream may leave more. This is finite robustness for a fixed future gap cap and does not prove a new infinite prime-gap or Gilbreath bound.
