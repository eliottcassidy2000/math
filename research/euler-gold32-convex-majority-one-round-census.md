# The 176-state Gold32 majority closure appears in one round

The [distinct Gold32 closures](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md) give 72 actual orders after permutation-convex completion and a 176-state majority closure. Here **every one of the 176 states is already the majority of three distinct orders among the 72**. No nested majority evaluation or repeated input is necessary.

The 104 cyclic outputs split evenly: 52 have one directed triangle and 52 have two. More strikingly, the number of unordered three-order witnesses separates the two types. One-cycle outputs have 70–308 witnesses, and two-cycle outputs have 24–60. There is no overlap. The exact histogram, number of outputs at each witness multiplicity, is:

    one cycle:   70:4, 92:4, 106:4, 132:12, 136:12, 196:12, 308:4
    two cycles:  24:4, 36:12, 52:24, 60:12

Enumerate the 72 linear extensions of the same fixed six-comparison poset and compute all C(72,3)=59640 coordinatewise majorities. The previously proved 176-state closure provides an upper bound, so exact equality verifies stabilization in a single round. This does not claim one-round stabilization for arbitrary posets or arbitrary relations.

```js
const out=(()=>{

const n=6,rows=[];
function gen(S){if(S.length===6){const P=S.map((_,i)=>S.indexOf(i));if(![0,2,3].every(x=>[4,5].every(y=>P[x]<P[y])))return; rows.push(S);return;}for(let i=0;i<6;i++)if(!S.includes(i))gen([...S,i]);}gen([]);
const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!([0,2,3].includes(i)&&[4,5].includes(j)))pairs.push([i,j]);
const mask=S=>pairs.reduce((x,[a,b],i)=>x|((S.indexOf(a)<S.indexOf(b)?1:0)<<i),0);
const A=rows.map(mask),set=new Set(A),M=new Map;
for(let x=0;x<A.length;x++)for(let y=x+1;y<A.length;y++)for(let z=y+1;z<A.length;z++){
 const a=A[x],b=A[y],c=A[z],m=(a&b)|(b&c)|(c&a);M.set(m,(M.get(m)??0)+1);
}
function cycles(x){const adj=(i,j)=>i<j?(pairs.findIndex(([a,b])=>a===i&&b===j)<0||((x>>pairs.findIndex(([a,b])=>a===i&&b===j))&1)===1):!adj(j,i);let c=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)if(adj(i,j)===adj(j,k)&&adj(j,k)===adj(k,i))c++;return c;}
const h={},q={},by={},orbit={};let min=Infinity,max=0;for(const [x,k] of M){let n=cycles(x);h[n]=(h[n]??0)+1;if(n){(by[n]??={})[k]=(by[n][k]??0)+1;min=Math.min(min,k);max=Math.max(max,k);q[k]=(q[k]??0)+1;}}
return {states:M.size,h,q,min,max,by};
})();
if(JSON.stringify(out)!=="{\"states\":176,\"h\":{\"0\":72,\"1\":52,\"2\":52},\"q\":{\"24\":4,\"36\":12,\"52\":24,\"60\":12,\"70\":4,\"92\":4,\"106\":4,\"132\":12,\"136\":12,\"196\":12,\"308\":4},\"min\":24,\"max\":308,\"by\":{\"1\":{\"70\":4,\"92\":4,\"106\":4,\"132\":12,\"136\":12,\"196\":12,\"308\":4},\"2\":{\"24\":4,\"36\":12,\"52\":24,\"60\":12}}}")throw Error("one-round census");
console.log(out);
```
