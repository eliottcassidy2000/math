# Every minimum-count lag-three bank on N≥10 has best amplification 9/2

In the [twin-block product-bank model](https://github.com/eliottcassidy2000/math/blob/1fd96034f4dd0eabfb194fde2d36c496bc62be8e/research/heraclitus-hardy-littlewood-product-tests-unflagged-lies.md), assume positive block counts, one arbitrary wrong product report, and bounded log-error in the other reports. At maximum lag three and the optimal budget ceil(3N/2), the least achievable worst log-error amplification is
```
9/2   for every N ≥ 10.
```
This extends the [exact census at 10, 12 and 14](https://github.com/eliottcassidy2000/abstract-structures/blob/a69425e950cf5516fdb2584508ea3c28475d0315/abstract-concepts/hardy-littlewood-twin-product-lag-three-cells-10-12-14.md) and improves the all-length ceiling 11/2 in [the minimum-count existence theorem](https://github.com/eliottcassidy2000/math/blob/9c7ffc661d870ecb5fc6e3dc26b5f846691108f6/research/riemann-hardy-littlewood-lag-three-product-banks-all-lengths.md). The smaller seven- and nine-block cells can attain 7/2; the eight-block exception cannot have the degree-floor budget at this lag.

## Why a ten-block boundary rules out 7/2 at arbitrary length

Use the product-bank theorem: after deleting any two report edges, the shortest odd closed walk from each vertex must exist, and the largest such length D gives amplification D/2. Work in the bipartite double cover, using distance from (i,0) to (i,1). At the degree-floor budget, all vertices have degree 3 if N is even; for odd N exactly one vertex has degree 4.

An odd closed walk of length at most seven from block 0 can visit only blocks 0–9: at every visit it is at distance at most three steps from one of its two endpoints, and every edge has lag at most three. Thus, to refute D≤7, it suffices to find one pair of deletions within those ten blocks that separates the two endpoint sheets at distance seven. Edges to blocks 10–12 may be left open in the extension; their only role here is to supply the assigned degree of a late prefix vertex. The filter allows as many as four incidences at each of those three open sites, which is at least as permissive as any valid completion. For N<13 the same enumeration is valid as a superset, since a nonexistent tail site simply gets no edges.

Exhaustively assign the forward edges of blocks 0–9, using the three possible forward neighbors and enforcing each prefix degree when that block is processed. If all ten degrees are three, there are 4,611 possible prefixes and none passes the endpoint test. If the prefix contains the single degree-four vertex, passing counts indexed by its position 0,…,9 are
```
0, 86, 209, 343, 188, 148, 89, 3, 3, 0.
```
Thus in an odd bank the defect has to be at distance 1 through 8 from **both** ends, which entails N≤17. Every even N≥10 is already excluded from D≤7, and every odd N≥19 is excluded by the two ends. At N=11,13,15,17, keep only the feasible defect locations and the passing prefixes, then enumerate the remaining lag-three edges. There are respectively 13,152,135,17 completed banks after that left-prefix filter. None has D≤7 after checking every pair deletion and every vertex. Odd walk lengths are odd integers, so D≥9 throughout.

## Upper witnesses

A digit encodes the forward edges at offsets 1, 2, 3 as three bits. The ten rows are:
```
10 7324566210
11 77224566210
12 752645264310
13 7710334566210
14 73245664126310
15 771033265454310
16 7324566414566210
17 77103311334566210
18 732456641456644310
19 7710331133265454310
```
The first five were available as base rows in the earlier construction. Each row has the minimum product count and passes the distance-nine test after every two deletions. For arbitrary N≥10 tile the base length in 10,…,19 congruent to N modulo ten with additional ten-block cells. Only the base can be odd, so the product counts add to ceil(3N/2). The cells are disjoint and all survive the global two-deletion test.

The archive's [Petersen and two-stage noisy-product result](https://github.com/eliottcassidy2000/math/blob/879e918d4c1ccaeff428128ac0c93b980efe4e12/research/hardy-littlewood-product-banks-many-faults-sharp-degree-bound.md) deliberately relaxes the distance geometry; the lower bound here is specifically the lag-three boundary. It does not prove anything about concentration of actual twin-prime block products.

## Exact replay

~~~js
function prefixes(L,outside,defect){
 const N=L+3, deg=new Uint8Array(N), E=[];let leaves=0,ok=0,example=null, masks=[];
 const t=Array.from({length:N},()=>[]);
 function audit(){
  leaves++;let R=Math.max(0,L-9);
  for(let v=0;v<R;v++){
   const lo=Math.max(0,v-9),hi=v+9, edges=[];
   for(let k=0;k<E.length;k++)if(E[k][0]>=lo&&E[k][1]<=hi)edges.push(k);
   const d=new Int8Array(2*N),Q=new Int8Array(2*N);
   for(let i=0;i<edges.length;i++)for(let j=i+1;j<edges.length;j++){
    const a=edges[i],b=edges[j];d.fill(-1);d[v]=0;Q[0]=v;let h=0,e=1,good=false;
    while(h<e){const z=Q[h++],u=z%N,shift=z<N?N:0,c=d[z]+1;if(c>7)continue;
      for(const [x,k] of t[u]){if(k===a||k===b||x<lo||x>hi)continue;const w=x+shift;if(w===v+N){good=true;break;}if(d[w]<0){d[w]=c;Q[e++]=w;}}
      if(good)break;
    }if(!good)return;
   }
  }ok++;masks.push(Array.from({length:L},(_,i)=>E.filter(e=>e[0]===i).reduce((s,e)=>s+(1<<(e[1]-e[0]-1)),0)).join(''));if(!example)example=E.map(z=>z.slice());
 }
 function go(i){if(i===L){audit();return;}const need=(i===defect?4:3)-deg[i];for(let mask=0;mask<8;mask++){
  if(((mask&1)+((mask>>1)&1)+(mask>>2))!==need)continue;
  const v=[];for(let j=0;j<3;j++)if((mask>>j)&1)v.push(i+j+1);
  if(v.some(z=>deg[z]>=(z<L?(z===defect?4:3):outside)))continue;
  for(const z of v){deg[z]++;let k=E.length;E.push([i,z]);t[i].push([z,k]);t[z].push([i,k]);}
  go(i+1);for(const z of v){deg[z]--;E.pop();t[i].pop();t[z].pop();}
 }}
 go(0);return {L,leaves,ok,example,masks};
}function minimal(N,H,P){
let V=new Uint8Array(N),E=[],find=null,sampled=0;
function valid(){sampled++;const a=Array.from({length:2*N},()=>[]),Q=new Int16Array(2*N),D=new Int16Array(2*N);
E.forEach(([u,v],j)=>{a[u].push([v+N,j]);a[v].push([u+N,j]);a[u+N].push([v,j]);a[v+N].push([u,j]);});
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let s=0;s<N;s++){D.fill(-1);D[s]=0;Q[0]=s;let h=0,t=1,ok=false;while(h<t){let u=Q[h++],d=D[u]+1;if(d>H)continue;for(const [v,k] of a[u])if(k!==i&&k!==j){if(v===s+N){ok=true;break;}if(D[v]<0){D[v]=d;Q[t++]=v;}}if(ok)break;}if(!ok)return false;}return true;}
function go(i,S){if(i===10 && !P[S].has(Array.from({length:10},(_,t)=>E.filter(e=>e[0]===t).reduce((s,e)=>s+(1<<(e[1]-e[0]-1)),0)).join('')))return false;if(i===N){if(!valid())return false;find=E.map(v=>v.slice());return true;}
const k=(i===S?4:3)-V[i],m=Math.min(3,N-i-1);if(k<0||k>m)return false;
for(let t=0;t<1<<m;t++)if((t&1)+((t>>1)&1)+(t>>2)===k){let W=[];for(let j=0;j<m;j++)if(t>>j&1)W.push(i+j+1);if(W.some(j=>V[j]===(j===S?4:3)))continue;
 for(let j of W){V[j]++;E.push([i,j]);}if(go(i+1,S))return true;for(let j of W){V[j]--;E.pop();}}
return false;}
if(N%2===0)go(0,-1);else for(let S=Math.max(1,N-9);S<=Math.min(8,N-2);S++)if(go(0,S))break;
return {N,H,sampled,mask:find&&Array.from({length:N},(_,i)=>find.filter(z=>z[0]===i).reduce((s,z)=>s+(1<<(z[1]-i-1)),0)).join("")};
}const M={10:"7324566210",11:"77224566210",12:"752645264310",13:"7710334566210",14:"73245664126310",15:"771033265454310",16:"7324566414566210",17:"77103311334566210",18:"732456641456644310",19:"7710331133265454310"};
function check(N,mask){
 const E=[];for(let i=0;i<N;i++)for(let k=0;k<3;k++)if(Number(mask[i])>>k&1)E.push([i,i+k+1]);
 if(mask.length!==N||E.length!==Math.ceil(3*N/2)||E.some(e=>e[1]>=N))throw Error("bank");
 const T=Array.from({length:2*N},()=>[]);
 E.forEach(([a,b],j)=>{T[a].push([b+N,j]);T[b].push([a+N,j]);T[a+N].push([b,j]);T[b+N].push([a,j]);});
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let s=0;s<N;s++){
  const D=new Int8Array(2*N).fill(-1),Q=[s];D[s]=0;
  for(let q=0;q<Q.length&&D[s+N]<0;q++)if(D[Q[q]]<9)
   for(const [v,k] of T[Q[q]])if(k!==i&&k!==j&&D[v]<0){D[v]=D[Q[q]]+1;Q.push(v);}
  if(D[s+N]<0)throw Error([N,i,j,s]);
 }
}
const expect=[0,86,209,343,188,148,89,3,3,0],P=[];
for(let i=-1;i<10;i++){
 const z=prefixes(10,4,i);
 if(i===-1?(z.leaves!==4611||z.ok!==0):z.ok!==expect[i])throw Error([i,z.ok]);
 if(i>=0)P[i]=new Set(z.masks);
}
for(const [N,c] of [[11,13],[13,152],[15,135],[17,17]]){
 const z=minimal(N,7,P);if(z.mask||z.sampled!==c)throw Error(JSON.stringify(z));
}
for(const [N,m] of Object.entries(M))check(Number(N),m);

~~~
