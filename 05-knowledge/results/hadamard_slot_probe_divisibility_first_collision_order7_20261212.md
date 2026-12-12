# Fixed-color Hamilton readers: product divisibility and first collision at order seven

This sharpens the search for the first Chan–Pak slot-reader ambiguity after [Euler's physical closing seam](https://github.com/eliottcassidy2000/math/commit/02318e46ceeb0afecd23aac2b2fd7840015d204e). Let F_T(x) be the path-slot polynomial, counting covers into x labeled directed-path slots, possibly empty, with F_T(1)=H(T). Use the repo's odd-cycle packing identity F_T(x)=G_T(2x,x) (also follows by specializing the [Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569)).

## One shared integral polynomial, all probe depths

For tournaments T,U of the same positive order n, the packing identity gives

    F_T(x)−F_U(x)=2 x^δ R(x²),    δ=1 (odd n), 2 (even n),   R∈Z[z].

Every nonempty disjoint odd-cycle packing contributes a factor 2, and each odd cycle drops the x-degree by an even number. The leading x^n term cancels; the x-exponent stays positive throughout, and is at least two for even n. If F_T(q)=F_U(q) for each q in a set Q of *distinct positive integers ≥2*, then each q² is a root of R. Monic division in Z[z] gives

    2 ∏_{q∈Q} (q²−1) divides H(T)−H(U).

For q=2 the price is 6; for q=3 it is 16, not merely a statement modulo 4 or 8. This is a product even if the factors q²−1 share primes, since the integer roots are distinct. Also, if the H values differ, the order is at least 2|Q|+3 for odd n or 2|Q|+4 for even n by degree. In the language of probes, shared integral transport tells you more than taking the least common multiple of unrelated local congruences.

## Exact first-order census

At every order below seven, **any** fixed integer q≥2 distinguishes unequal H values. At order seven the only q that fail are **2 and 3**. The seven-vertex counterexamples below are encoded by rows of outgoing-neighbor bitsets:

* q=2: [104,81,3,70,13,30,52] and [104,81,67,6,13,30,56] both give F(2)=1812, with H=159 and 153. Their polynomial difference (second minus first) is 2x(x²−4). This attains the six-path price one vertex earlier than the previous example.
* q=3: [88,65,3,6,78,31,44] and [80,73,67,69,78,31,32] both give F(3)=8649, with H=91 and 123. The difference (second minus first) is −2x(x²−9)(x²+1). The smallest gap with equal F(3) at this order is 32 (the all-order lower bound is 16).

The exhaustive replay below takes one representative per order-(n−1) labeled orbit and every apex mask; hence every n-vertex class is covered. It counts slots with a subset convolution, then interpolates the reduced degree-at-most-two polynomial from q=1,2,3. The distinct polynomials at n=4,5,6,7 number 3,8,24,156. All integer q≥2 are checked exactly via the root bound: if each coefficient of every reduced polynomial has absolute value ≤M, a nonzero difference polynomial has no root with absolute value >1+2M, by the usual Cauchy bound. Orders at most three are immediate. At seven the explicit positive collisions are at q=2,3 only, and a direct min-gap check of the same summed evaluations yields 6 and 32.

```js
function scan(n){
 const pairs=m=>{let p=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)p.push([i,j]);return p};
 const P=pairs(n-1),ar=Array(n).fill(0),seen=new Uint8Array(1<<P.length),reps=[], perms=[];
 function pp(a,left){if(!left.length){perms.push(a);return}for(const j of left)pp(a.concat(j),left.filter(x=>x!==j))}
 pp([],Array.from({length:n-1},(_,i)=>i));
 function set(c){ar.fill(0);for(let e=0;e<P.length;e++){const [i,j]=P[e];if(c>>e&1)ar[i]|=1<<j;else ar[j]|=1<<i;}}
 for(let c=0;c<seen.length;c++)if(!seen[c]){reps.push(c);set(c);for(const q of perms){let z=0;for(let e=0;e<P.length;e++){const [i,j]=P[e];z|=(ar[q[i]]>>q[j]&1)<<e;}seen[z]=1}}
 const all=(1<<n)-1, D=new Int32Array((1<<n)*n), H=new Int32Array(1<<n), C=new Int32Array(1<<n), maps=Array.from({length:8},()=>new Map()), maxs=Array(8).fill(0), polys=new Map(),hits=Array(8).fill(null), bounds=Array(8).fill(null);
 const bit=Int32Array.from({length:1<<n},(_,x)=>Math.log2(x&-x)|0);
 for(const c of reps)for(let m=0;m<1<<(n-1);m++){
   set(c);ar[n-1]=m;for(let i=0;i<n-1;i++)if(!(m>>i&1))ar[i]|=1<<(n-1);
   D.fill(0);H.fill(0);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;H[0]=1;
   for(let s=1;s<=all;s++)for(let ii=s;ii;ii&=ii-1){const i=bit[ii&-ii],t=s^(1<<i);if(t)for(let jj=t&~ar[i];jj;jj&=jj-1){const j=bit[jj&-jj];D[s*n+i]+=D[t*n+j];}H[s]+=D[s*n+i];}
   C.fill(0);C[0]=1;const vr=[];for(let q=1;q<=3;q++){for(let s=all;s>0;s--){let x=C[s];for(let t=s;t;t=(t-1)&s)x+=H[t]*C[s^t];C[s]=x;}vr.push(C[all]);if(q===1&&C[all]!==H[all])throw Error();if(q>=2){const z=C[all],k=H[all],o=maps[q].get(z),board=[c,m];if(o&&o.k!==k){if(!hits[q])hits[q]={z,k,o,board};const g=Math.abs(k-o.k);if(bounds[q]===null||g<bounds[q])bounds[q]=g;}else if(!o)maps[q].set(z,{k,board});} }polys.set(vr.toString(),vr);
 }
 return{n,reps:reps.length,boards:reps.length*(1<<(n-1)),hits,bounds,polys:Array.from(polys.values())}
}
for(let n=4;n<=7;n++){
 const r=scan(n);
 const rows=r.polys.map(z=>{
  const t=z.map((u,i)=>(u-(i+1)**n)/(i+1)**(n%2?1:2));
  const a=((t[2]-t[0])/8-(t[1]-t[0])/3)/5,b=(t[1]-t[0])/3-5*a,c=t[0]-a-b;
  if([a,b,c].some(x=>x%1))throw Error('interpolation');
  return [a,b,c]
 });
 const cap=Math.max(...rows.flat().map(Math.abs)), gaps={};
 for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++){
  const [a,b,c]=rows[i].map((v,k)=>v-rows[j][k]);
  if(a+b+c===0)continue;
  for(let q=2;q*q<=2*cap+1;q++)if(a*q**4+b*q*q+c===0){
   gaps[q]=Math.min(gaps[q]??Infinity,Math.abs(a+b+c));
  }
 }
 console.log(n,rows.length,gaps);
}
```

This is a count and separability result about the metagraph's arithmetic readers, not a proof giving every absolute target.
