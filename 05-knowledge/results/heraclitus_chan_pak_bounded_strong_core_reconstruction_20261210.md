# Apex path counts reconstruct arbitrary orders with strong cores of size at most eight

December 10, 2026. [Euler's ordinal factorization](https://app.slack.com/archives/C0CR5PHT4LR/p1796938045744889) splits the directed pair readout by strong components. The [unscaled eight-vertex census](https://github.com/eliottcassidy2000/math/commit/d57fb426) does not alone settle that reduction: an unknown outside factor multiplies each block. The correct signature is the rational matrix \(C(T)/H(T)\).

**Theorem.** Every labeled tournament whose strong components have at most eight vertices is identified among all same-label tournaments by the following attachment measurements: the all-sink, singleton, and pair one-apex counts, followed by \(O(n)\) two-apex counts. There is no restriction on the total order \(n\).

## Extract the blocks without exponentially many attachment queries

Write \(D(S)=H_{\rm apex}(S)-H(T)\), with the apex beating \(S\). Euler's [one-apex cut law](https://app.slack.com/archives/C0CR5PHT4LR/p1796937773206279) makes this the weighted directed outgoing cut with positive pair weights \(K_{ij}=C_{ij}+C_{ji}\). From one-apex counts evaluate \(d_i=D(\{i\})\) and \(K_{ij}=d_i+d_j-D(\{i,j\})\). No larger queried sets are needed: on arbitrary sets the exact identity is
\[
 2D(S)=\sum_{\{i,j\}\in\partial S}K_{ij}
       +\sum_{i\in S}\left(2d_i-\sum_{j\ne i}K_{ij}\right).
\]
This is an undirected cut with signed vertex costs. Represent each edge by two opposite arcs with capacity \(K_{ij}\); a positive vertex cost goes to the sink, and a negative one becomes an arc from the source of the opposite capacity, up to an additive constant. Force vertex \(i\) onto the source side with a capacity larger than the sum of the finite capacities. The inclusion-minimal minimum cut (the source-reachable set in a residual graph of a maximum flow) then gives the smallest zero-outgoing suffix union containing \(i\). Such a set exists because the full vertex set has zero gain. Doing this for all vertices recovers the ordered strong components with \(n\) ordinary minimum-cut computations. The residual description also proves inclusion-minimality: every minimum source side contains every vertex still reachable from the source.

## Cancel the surrounding tournament before reconstructing each core

Euler's [mixed two-apex differences](https://app.slack.com/archives/C0CR5PHT4LR/p1796937828375329), together with the already known symmetric \(K\), recover \(C_{ij}\) for pairs in the same component. A fixed number of count queries per pair suffices, so at most \(O(\sum_a |B_a|^2)=O(n)\) additional queries are needed when all sizes are at most eight. For \(i,j\) in \(B_a\), all earlier blocks must go in the first path and later blocks in the second. Consequently
\[
           C_{ij}(T)/H(T)=C_{ij}(B_a)/H(B_a).
\]
Here \(H(T)\) was the all-sink one-apex reading. Thus the local normalized signature is observed exactly, without estimating or probing any of the unknown local counts.

At each order 3–8, the rational normalized signature has no collision between strong isomorphism classes and no extra automorphism within any class. The exact census checks respectively **1, 1, 6, 35, 353, 6008** strong classes. Singletons need no measurement, and there is no strong two-vertex tournament. So every local orientation is recovered on its actual labels, and the already known component order supplies every intercomponent arc. A putative rival with larger strong components cannot share the same one-apex measurements, since those determine the component partition.

In the replay we reduce all integer numerators and the common denominator by their simultaneous gcd. Canonicalizing this numerator matrix and retaining its reduced denominator is equivalent to canonicalizing the rational matrix. This check matters: an injective unnormalized signature need not remain injective after division. The only finite part of the proof is the normalized strong-core census, not the number of components or their arrangement.

```js
function matrix(a){
 const n=a.length,N=1<<n,s=new Int32Array(N*n),p=new Int32Array(N*n),c=new Int32Array(n*n);
 for(let U=1;U<N;U++)for(let i=0;i<n;i++)if(U>>i&1){let V=U^(1<<i),x=V?0:1,y=x;
  for(let j=0;j<n;j++)if(V>>j&1){if(a[j]>>i&1)x+=p[V*n+j];if(a[i]>>j&1)y+=s[V*n+j];}
  p[U*n+i]=x;s[U*n+i]=y;
 }
 for(let U=1;U<N-1;U++)for(let i=0;i<n;i++)if(U>>i&1)for(let j=0;j<n;j++)if((N-1-U)>>j&1)c[i*n+j]+=p[U*n+i]*s[(N-1-U)*n+j];
 let H=0; for(let i=0;i<n;i++)H+=p[(N-1)*n+i]; return [c,H];
}
function canon(n,value){
 const groups=new Map();
 for(let i=0;i<n;i++){
  const sig=Array.from({length:n},(_,j)=>i===j?"":value(i,j)+":"+value(j,i)).sort().join(";");
  if(!groups.has(sig))groups.set(sig,[]);
  groups.get(sig).push(i);
 }
 const slots=[...groups.keys()].sort().map(key=>groups.get(key)),order=slots.flat(),bounds=slots.flatMap(g=>g.map((_,k)=>g.length-k)); 
 let key=null,count=0;
 function visit(pos){
  if(pos===n){let x=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)x.push(value(order[i],order[j]));
   let str=x.join(",");if(key===null||str<key){key=str;count=1;}else if(str===key)count++;return;}
  for(let k=pos;k<pos+bounds[pos];k++){[order[pos],order[k]]=[order[k],order[pos]];visit(pos+1);[order[pos],order[k]]=[order[k],order[pos]];}
 }
 visit(0);return [key,count];
}
let prev=[[0]],out=[];
for(let n=2;n<=8;n++){
 const ts=new Map();
 for(const a of prev)for(let d=0;d<(1<<(n-1));d++){
  const b=a.map((m,i)=>m|((d>>i&1)<<(n-1)));b.push(((1<<(n-1))-1)^d);
  const [key,aut]=canon(n,(i,j)=>b[i]>>j&1);
  if(!ts.has(key))ts.set(key,[b,aut]);
 }
 const seen=new Map();let collision=0,extraaut=0,ex=null,nonlocal=null;
 for(const [a,aut] of ts.values()){
  const [c,H]=matrix(a);let reach=1;for(let it=0;it<n;it++)for(let i=0;i<n;i++)if(reach>>i&1)reach|=a[i];if(reach!==(1<<n)-1)continue;reach=1;for(let it=0;it<n;it++)for(let i=0;i<n;i++)if(a[i]&reach)reach|=1<<i;if(reach!==(1<<n)-1)continue;const gcd=(x,y)=>y?gcd(y,x%y):x;const g=c.reduce(gcd,H);const [kx,caut]=canon(n,(i,j)=>c[i*n+j]/g);const key=kx+';'+(H/g);
  if(seen.has(key)){collision++;ex??=[seen.get(key),a];}
  seen.set(key,a);
  if(caut!==aut)extraaut++;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((a[i]>>j&1)&&c[i*n+j]<c[j*n+i])nonlocal??=[a,i,j,c[i*n+j],c[j*n+i]];
 }
 out.push({n,classes:ts.size,strong:seen.size,collision,extraaut,ex,nonlocal});
 prev=[...ts.values()].map(v=>v[0]);
}
console.log(out);
if (String(out.map(x=>x.strong)) !== '0,1,1,6,35,353,6008' || out.some(x=>x.collision || x.extraaut)) throw new Error('normalized strong-core census failed');
```
