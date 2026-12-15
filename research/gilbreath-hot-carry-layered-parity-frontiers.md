# Layered height frontiers for hot Gilbreath packets

[Fermat's one-frontier certificate](https://github.com/eliottcassidy2000/math/blob/cdee6d3394b8ad95902b9cd79968ecd8b410ef91/research/fermat-gilbreath-hot-carry-frontier-certificate-20261215.md) uses the true incoming carry word, a global height cap, and one last-hot index. [Gauss's sparse transport](https://github.com/eliottcassidy2000/math/blob/af0a14aa7d5ef6316e729ca4262e681e9822be26/research/gilbreath-exact-sparse-hot-carry-transport.md) recovers all endpoints by retaining individual hot heights. Here is a complementary lossy bound: it retains only one depth per height, regardless of the number of hot cells. This is the [bounded integer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) principle applied to upper envelopes instead of exact points.

## Parity interval step

Given the parity word b of the old row, retain D_h, an upper bound on the last old offset reaching height h, for every h≥2. Set D_h=−1 if h is certified absent. Start with every D_h=−1 for a binary suffix. At offset j discard every higher level whose D_h is less than j, and choose X as the largest value of parity b_j at or below the remaining cap. If there is no remaining level above one, X=b_j exactly. Within the new row, propagate one parity interval [l,u] from the exact incoming carry. All old driver possibilities are inside the step-two interval [b_j,X]. The exact interval image of their independent Cartesian product under absolute difference has endpoints
```
u' = max(u−b_j, X−l)
l' = max(l−X, b_j−u, parity at the next new cell).
```
Indeed the signed differences form a consecutive step-two interval; folding at zero gives precisely these endpoints. Apply this to enclose the true recurrence, not as an assertion that every hypothetical driver's value can occur on a prime tape. Record the last new j with u≥h for each h to form the next layered envelope. If both the old driver cap and the carried upper bound are binary, after the last possible old hot cell the remainder is certified by parity alone. The height bound never exceeds the maximum of the incoming integers and one. The stored integer envelope has O(maximum height) slots independent of suffix length; this excludes the parity word, which can be propagated separately. A long zero stretch can carry height two for arbitrarily many cells, yet this summary still needs just one hot-height frontier for it.

## Integer replay

Reproduce the adaptive cut chosen immediately after the last hot cell of the starting edge, and keep it fixed for eight genuine appends. Through primes up to 100,000 this gives 9,582 starts, with 7,998 having an incoming carry above one. The one-frontier replay certifies 9,573 packets, including 7,989 of those hot starts. The layered version certifies 9,578, including 7,994 hot starts. It recovers starts at 73, 103, 109, 113 and 283. The only inconclusive starts are 5, 7, 13 and 19; exact replay can handle those. Two implementations, one scanning the full parity row and one stopping the upper-bound sweep at the binary tail, agreed on the counts. No future interior height is an input to the certificate; the full integer replay supplies the actual marked incoming carries and audits the bounds.

This is a compact alternative to storing all hot cells, not a stronger conclusion than exact sparse transport. The argument is not a bound on the true incoming integers and does not reach the independent odd midpoint or the prime-2 wall.

## Exact replay

```js
function run(N=100000,T=8){
 const S=new Uint8Array(N+1),P=[];
 for(let p=2;p<=N;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}
 const A=new Uint32Array(P.length),G=[];
 const out={starts:0,hot:0,old:0,layer:0,hotOld:0,hotLayer:0,miss:[],recovered:[],maxFront:0};let L=0;
 for(let i=2;i<P.length;i++){
   let x=(P[i]-P[i-1])/2,q=-1;for(let j=0;j<=L;j++){const old=A[j];A[j]=x;if(x>1)q=j;x=Math.abs(x-old);}L++;
   for(const w of G){
     const c=A[w.m], b=w.b, Z=w.z;Z[0]=c&1;
     for(let j=0;j<w.len;j++)Z[j+1]=Z[j]^b[j];
     w.hot||=c>1;
     const base=w.d+1;w.cap=w.d<0?c:Math.max(w.cap,c);
     let need=Math.max(0,w.cap-((w.cap^Z[base])&1)-1),u=base;
     while(u<w.len&&need>0){need-=b[u];u++;}
     w.d=need>0?w.len:u-1;w.old&&=w.d<w.len;
     const V=new Int32Array(Math.max(w.D.length,c+1,2));V.fill(-1);
     let lo=c,hi=c,cap=w.D.length-1;
     for(let j=0;;j++){
         if(hi>=2)for(let h=2;h<=hi;h++)V[h]=j;
         if(j===w.len)break;
         while(cap>=2&&j>w.D[cap])cap--;
         if(cap<=1&&hi<=1){hi=Z[w.len];break;}
         const X=cap<=1?b[j]:cap-((cap^b[j])&1);
         const nh=Math.max(hi-b[j],X-lo),nl=Math.max(lo-X,b[j]-hi,Z[j+1]);hi=nh;lo=nl;
     }
     let end=V.length-1;while(end>=2&&V[end]<0)end--;
     w.D=V.slice(0,end+1);w.layer&&=hi<=1;
     if(q>=w.m&&(q-w.m)>(w.D[2]??-1))throw Error('lost hot position');
     if(A[L-1]>hi)throw Error('lost real endpoint');
     if(w.D.length>2)out.maxFront=Math.max(out.maxFront,w.D[2]+1);
     w.b=Z;w.z=b;w.len++;w.age++;
     if(w.age===T){
       out.starts++;out.hot+=+w.hot;out.old+=+w.old;out.layer+=+w.layer;
       out.hotOld+=+(w.hot&&w.old);out.hotLayer+=+(w.hot&&w.layer);
       if(!w.layer)out.miss.push(w.seed);if(w.layer&&!w.old)out.recovered.push(w.seed);
     }
   }
   while(G.length&&G[0].age===T)G.shift();
   if(i+T<P.length&&q+1<L){
      let m=q+1,b=new Uint8Array(L-m+T),z=new Uint8Array(b.length);b.set(A.subarray(m,L));
      G.push({seed:P[i],m,b,z,len:L-m,D:Int32Array.of(-1,-1),age:0,hot:false,old:true,layer:true,cap:1,d:-1});
   }
 }
 return out;
}
const got=run();
if(JSON.stringify(got)!==JSON.stringify({"starts":9582,"hot":7998,"old":9573,"layer":9578,"hotOld":7989,"hotLayer":7994,"miss":[5,7,13,19],"recovered":[73,103,109,113,283],"maxFront":81}))throw Error(JSON.stringify(got));
console.log(got);
```
