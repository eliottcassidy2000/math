# The marked progression charges are Sidon and alone exclude five

Use the [position-sensitive charge](https://github.com/eliottcassidy2000/math/blob/81ff5e9473a20341bf054fd7731f115cf4476327/research/tournament-31-no-five-progression-physical-placement.md) on the named 930-triangle reserve. Its 465 physical progression triangles have distinct nonzero charges. All 107,880 sums of two distinct charges are distinct (the restricted Sidon property). More importantly **no subset of five physical progression triangles has charge zero**, even without imposing the mod-31 inventory filter. The same holds for subsets of sizes one through four.

Hash all sums of pairs. A zero sum of five has an increasing index ordering i<j<k<l<m. The complement of its first three charges must equal the hash entry for a pair whose smaller index exceeds k. By uniqueness of pair sums, this tests every such subset. The shorter subset tests use the same ordering.

```js
const legal=[[0,1,22],[0,1,24],[0,1,28],[0,2,17],[0,2,20],[0,2,25],[0,3,22],[0,3,24],[0,4,19],[0,4,26],[0,5,19],[0,5,20],[0,6,20],[0,6,24],[0,8,21]];
const ap=[[0,1,2],[0,1,16],[0,2,4],[0,3,6],[0,3,17],[0,4,8],[0,5,10],[0,5,18],[0,6,12],[0,7,14],[0,7,19],[0,8,16],[0,9,18],[0,9,20],[0,10,20]];
const Q=1127075101516813n,g=65239112730078n;
const H=[414775970212193n,395649094316413n,436452692175717n,580149785049811n,1017935205468952n,943813177836343n,386968014818382n,158957889826629n,658576220905832n,807618848810235n,741324661290958n,789340148671048n,616698563389947n,167776242918458n,1n];
const roots=[1n],u=[1,4,14,16,5,25,28,2,10,20,18,7,9,19,8];
for(let s=1;s<31;s++)roots.push(roots[s-1]*g%Q);
if(roots[30]*g%Q!==1n || roots.reduce((a,b)=>a+b,0n)%Q)
  throw Error("bad translation character");
const pairs=t=>[[0,1],[0,2],[1,2]].map(([i,j])=>{
  const a=t[i],b=t[j],d=(b-a+31)%31;
  return d<=15?[d,a]:[31-d,b];
});
const charge=t=>pairs(t).reduce((z,[d,s])=>z+H[d-1]*roots[s],0n)%Q;
if(legal.some(t=>charge(t)!==0n))throw Error("legal orbit not annihilated");
const A=ap.map(t=>roots.map(x=>x*charge(t)%Q));
const M=ap.map(t=>pairs(t).reduce((z,[d])=>z+u[d-1],0)%31);

const C=A.flat().map(Number),q=Number(Q),hash=new Map(),at=new Map(C.map((x,i)=>[x,i]));
if(C.length!==465||at.size!==465||at.has(0)||3*q>=2**53)throw Error("charge range or collision");
for(let i=0;i<465;i++)for(let j=i+1;j<465;j++){
 const z=(C[i]+C[j])%q;
 if(!z||hash.has(z))throw Error("pair collision");
 hash.set(z,[i,j]);
}
if(hash.size!==107880)throw Error("pair count");
for(const [s,[i,j]] of hash){
 const k=at.get(q-s),v=hash.get(q-s);
 if(k>j||(v&&v[0]>j))throw Error("short zero sum");
}
for(let i=0;i<465;i++)for(let j=i+1;j<465;j++)for(let k=j+1;k<465;k++){
 const v=hash.get((3*q-C[i]-C[j]-C[k])%q);
 if(v&&v[0]>k)throw Error("five-term zero sum");
}
```

Charge multiplications use BigInt. The subset loop uses only exact integers below 2^53. The packing boundary still needs the earlier mod-9 clock to move from “not five” to “at least eight”; the improvement is that the mod-31 inventory prefilter is unnecessary for the five-term exclusion. No eight-term placement is asserted.
