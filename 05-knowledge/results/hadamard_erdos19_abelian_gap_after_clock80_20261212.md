# Even abelian clocks have the same two-gap transition after 80

The [post-80 cyclic census](./hadamard_erdos19_degree9_clock_macrocosm_82_90_20261212.md) gives no nine-mark rulers at 82 or 84, then four affine classes at 86. The transition is unchanged over all even abelian groups: orders 82 and 86 force a cyclic group; the only noncyclic group at 84 is C_42×C_2, which also has no nine-mark ruler.

To normalize C_42×C_2, note that 24 of its 83 nonzero elements have a first coordinate that is a unit mod 42, while a nine-mark Sidon set misses only eleven nonzero differences. Choose a difference (u,b) with u a unit. A scaling of the first coordinate and the shear (x,y)→(x,y+x mod 2) send it to (1,0); the shear is a group automorphism because 42 is even. Translation sends the other endpoint to zero. Encode (x,y) by 2x+y. The normalized set thus contains 0 and 2, and cannot contain 1 because (0,1) is an involution. Enumerate the remaining increasing marks; the exact census has 433,261 accepted non-root prefixes and zero completions.

```js
const m=42,L=84,K=9;
const d=Array.from({length:L},()=>new Int8Array(L));
for(let j=1;j<L;j++)for(let i=0;i<j;i++){
 const x=(Math.floor(j/2)-Math.floor(i/2)+m)%m, y=(i^j)&1;
 d[j][i]=x===0||x===m/2 ? -1 : 2*Math.min(x,m-x)+y;
}
let nodes=0,solutions=0;
const A=[0,2];
function run(lo,hi,j){
 if(A.length===K){solutions++;return;}
 for(;j<=L-(K-A.length);j++){
  let u=lo,v=hi,k=0;
  for(;k<A.length;k++){
   const z=d[j][A[k]]; if(z<0)break;
   const b=1<<(z<32?z:z-32);
   if(z<32){if(u&b)break;u|=b;}else{if(v&b)break;v|=b;}
  }
  if(k===A.length){nodes++;A.push(j);run(u,v,j+1);A.pop();}
 }
}
run(1<<2,0,3);
if(nodes!==433261||solutions!==0)throw Error([nodes,solutions]);
```

Together with the seminar's order-80 abelian census, this makes 86 the second attainable even abelian address size for degree nine in this Sidon model. It has four shapes, none with missing nonzero differences equal to a subgroup minus zero. The missing sizes and the breakup of the unique relative-difference-set geometry are both literal, not features of a chosen embedding of the 80-clock.
