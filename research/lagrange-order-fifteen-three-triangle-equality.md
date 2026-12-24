# The order-15 three-reversal equality is attained

The [three-move cutoff](https://github.com/eliottcassidy2000/math/commit/010c6da275e4f8abc552294f0792aa0efe9a1456) established that one cannot go below the single-move cost for order at least 15. It left equality with nine changed edges open. Equality does occur at 15.

Label Paley(7) by 1 through 7 (forward differences 1,2,4 modulo 7). Border by a vertex 0 whose skew row is all +1 off-diagonal, giving the skew conference C. Put H=I+C and double it as the skew Hadamard
```
L = [ H     H  ]
    [−Hᵀ   Hᵀ ].
```
The skew condition is immediate and LLᵀ=16I since the cross products cancel. The first row has all +1, so delete 0 from L−I to get a DRT on indices 1 through 15.

Reverse the disjoint directed triangles (1,9,8), (4,12,11), (6,14,10). In these cyclic orders the three cross blocks are B,B,−B with
```
B = [− − +; − + −; + − −].
```
For the standard cyclic skew E, EB=−BE and ‖EB‖²_F=24. Every cross interaction therefore contributes −96, including when B is replaced by −B. The total defect is exactly 3·144−3·96=144, the single-reversal cost. This does not contradict the order-11 strict improvement.

This same doubled conference has 301 pairs of directed triangles with interaction −96 and exactly 28 unordered triple packs with all three interactions −96 for each of the 16 border choices. This is a census of the one doubled conference, not of all possible 15-vertex hosts.

```js
const count=()=>{
const pal=(p)=>{const Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));return Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i===j?0:Q.has((j-i+p)%p)?1:-1))};
const C=[[0,...Array(7).fill(1)],...pal(7).map(row=>[-1,...row])];
const H=C.map((r,i)=>r.map((x,j)=>i===j?1:x)),V=H[0].map((_,j)=>H.map(r=>r[j]));
const D=[...H.map((r,i)=>[...r,...r]),...V.map((r,i)=>[...r.map(x=>-x),...r])];for(let i=0;i<16;i++)D[i][i]=0;
const tets=[];
for(let root=0;root<16;root++){
 const S=D.map((r,i)=>r.map((s,j)=>s*D[root][i]*D[root][j]));
 const a=[];for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++)if(![i,j,k].includes(root)&&S[i][j]===S[j][k]&&S[j][k]===S[k][i])a.push(S[i][j]===1?[i,j,k]:[i,k,j]);
 const N=a.map(()=>new Set());
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
 if(a[i].some(x=>a[j].includes(x)))continue;
 const B=a[i].map(x=>a[j].map(y=>S[x][y]));
 let u=0;for(let s=0;s<3;s++)for(let t=0;t<3;t++)u+=(B[(s+1)%3][t]-B[(s+2)%3][t])*(B[s][(t+2)%3]-B[s][(t+1)%3]);
 if(u===-24)N[i].add(j);
 }
 let ct=0,ex;for(let i=0;i<a.length;i++)for(const j of N[i])for(const k of N[j])if(N[i].has(k)){ct++;ex??=[a[i],a[j],a[k]]}
 tets.push({root,ct,edge:N.reduce((s,r)=>s+r.size,0),ex});
}
return tets};
console.log(count());
```
