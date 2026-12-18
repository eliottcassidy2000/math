# At 143 progressions, pair displacement excludes every profile but (2,2,3)

Use the [mod-33 scalar census at 143](https://github.com/eliottcassidy2000/math/blob/f9457fee895133a8a215b69f9fb7fae6cd19bb42/research/tournament-31-named-reserve-143-scalar-inventories.md). Its three possible deficiency profiles reduce to **(2,2,3) up to rotation**, with 225 rather than 275 surviving signature inventories per orientation. That means progression occupancies (48,48,47); existence remains open. The new test avoids searching physical seven-cycles.

Let S_i be the set of singleton edges of colour i in the mixed triangles. Each such edge is replaced by a two-edge path of colour i−1 in its mixed triangle, with the same mod-two boundary. The leave in each colour has even degrees. Hence ∂S_i=∂S_(i+1) for each i. For each pair of colours, the union of their singleton edge sets is Eulerian, so orient its edges on closed circuits. Its signed step sum must be zero mod 31. This gives a necessary arithmetic test on the two layer multisets alone. It need not reconstruct the circuits or the common boundary.

On the [named reserve](https://github.com/eliottcassidy2000/math/blob/c9a2d03b676d606f837f1cc9b643f129ba8f16a6/research/tournament-31-named-reserve-146-excluded-by-charge-and-four-cycle.md), the double-edge charge of a mixed triangle is a fixed multiple of its singleton charge, with multipliers −10, 5, 20 modulo 33 in colours 0,1,2. This follows from the fifteen signatures: for every colour all five singleton layers are represented once. The signed steps are ±a·2^j mod 31 with a=1,3,5 according to colour. The exact replay traverses each singleton layer inventory, matches its three mod-33 residues, then tests the intersections of the signed sumsets pairwise.

| Sizes of (S₀,S₁,S₂) | Deficiencies | Mod-33 inventories | Pair displacement survivors |
|---|---|---:|---:|
| (0,4,8) | (1,5,1) | 225 | 0 |
| (0,7,5) | (3,4,0) | 330 | 0 |
| (3,4,5) | (2,3,2) | 275 | 225 |

The zero cases have an even smaller check: if S_i is empty, the next set must be Eulerian and its charge must be 22 mod 33 to supply 11 via the multiplier. There are just five charged multisets of size four and thirty of size seven; none admits signs closing mod 31 even before assigning vertices. Thus the short coupled checksum eliminates the saturated branch and one entirely deficient branch. By contrast, the remaining profile really needs geometry or a stronger arithmetic invariant.

Relation to the [four-fault positional checks](https://github.com/eliottcassidy2000/math/blob/c7decf3464ce5ffd8872e460e19bc514b30d1676/research/hardy-mersenne-four-fault-positional-check-exact-modulus.md): the new filter uses a signed circulation on pair unions, not the total of the singleton lengths or the physical start checksum. It is a finite named-reserve reduction, not a Steiner existence result.

```js
const W=[1,-2,4,-8,16],mul=[-10,5,20],sc=[1,3,5];
const mod=(x,p=33)=>(x%p+p)%p;
function opts(i,k){
 const a=[];
 function rec(j,n,v){
  if(j===4){
   const t=v.concat(n),r=t.reduce((z,x,i)=>z+x*W[i],0);
   const sig=[0,0,0];sig[i]=r;sig[(i+2)%3]=mul[i]*r;
   let S=1;
   const rot=(x,t)=>((x<<t)|(x>>>(31-t)))&0x7fffffff;
   for(let b=0;b<5;b++)for(let c=0;c<t[b];c++){
    const q=mod(sc[i]*2**b,31);S=rot(S,q)|rot(S,31-q);
   }
   a.push([sig,S]);return;
  }
  for(let c=0;c<=n;c++)rec(j+1,n-c,v.concat(c));
 }
 rec(0,k,[]);return a;
}
const key=v=>v.map(x=>mod(x)).join();
for(const [ks,want] of [[[0,4,8],[225,0]],[[0,7,5],[330,0]],[[3,4,5],[275,225]]]){
 const A=ks.map((k,i)=>opts(i,k)), C=new Map;
 for(const c of A[2]){const k=key(c[0]);if(!C.has(k))C.set(k,[]);C.get(k).push(c);}
 let n=0,r=0;
 for(const a of A[0])for(const b of A[1])for(const c of C.get(key(a[0].map((x,i)=>11-x-b[0][i])))??[]){
  n++;const S=[a[1],b[1],c[1]];
  // each signed sumset is symmetric, so equality is equivalent to opposite sums
  if(S.every((x,i)=>x&S[(i+1)%3]))r++;
 }
 if(n!==want[0]||r!==want[1])throw Error([ks,n,r]);
 console.log(ks,n,r);
}
```
