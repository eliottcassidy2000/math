# Nine phases have a unique zero-reversal height minimizer; three have exact alternatives

[Euler's exact zero-reversal height law](https://github.com/eliottcassidy2000/math/blob/dc85d8019a7934543d52611bb7179e678c1033d1/research/cyclic-thirteen-theta-zero-reversal-affine-height.md) gives the minimum peak comparison magnitude on the fixed sixteen-edge 5+1 support, preserving the first 13-adic digit and ternary depth a≥8. Retaining that same peak, count **all** integer corrections, and then minimize their total absolute correction. In nine of the twelve phases the peak optimizer is unique. The only exceptions are phases 2, 6 and 8, with 8, 9 and 2 optimizers respectively.

```
phase | peak optimizers | min sum of y | varying positions
0 | 1 | 1302 | 0
1 | 1 | 434 | 0
2 | 8 | 3958 | 10
3 | 1 | 3226 | 0
4 | 1 | 6622 | 0
5 | 1 | 6194 | 0
6 | 9 | 3798 | 12
7 | 1 | 1786 | 0
8 | 2 | 5102 | 4
9 | 1 | 3434 | 0
10 | 1 | 5478 | 0
11 | 1 | 3906 | 0
```

In every phase there is exactly **one** optimizer of total correction among the peak optimizers. In each of the three nonunique phases, the next larger total correction is separated by **26·3^a**, exactly. Phase 8 has a single four-edge cycle move between its two optimizers; the free positions are (0,8),(0,10),(8,12),(10,12). There is no similar binary description inferred merely from phases 2 and 6 having eight or nine solutions: their graphs of single-cycle moves have respectively degree sets {4,5} and {6,7}. This is specific to the marked support and first digit at 13.

## Finite exact reduction

Use the source's sixteen numerators n_e in the original arrow direction, with W=3^a and 40x_e=n_e+W y_e. A vector y must be balanced and y_e≡−W⁻¹n_e mod 520. For each phase write the already-proved minimum bracket height as H=(uW+v)/40. The lower bound x_e≥0 means y_e≥0 and allows y_e=0 precisely when n_e≥0. The upper bound x_e≤H−1 gives
```
W(y_e−u) ≤ v−40−n_e.
```
At a≥8 the absolute right-hand side is smaller than W. Thus y_e≤u, with equality allowed precisely on edges where v−40−n_e≥0. The residue is fixed by a mod 12, so the **whole finite feasible set** is identical at all depths in one phase. No rounding of x_e or height is involved. At u≤912 each coordinate has at most two candidates in its residue class. The balanced options below enumerate all possible y.

Since all x_e are nonnegative in the prescribed arrow directions, the total absolute correction equals (sum n_e+W sum y_e)/40. The finite sums have a unique lowest value in each phase. In the three nonunique cases the next sums exceed the minima by 1,040 respectively. Dividing by 40 gives the claimed exact gap. A single-cycle move is a pair of configurations whose differing support is one connected simple cycle; balance and two-valued coordinates make its changes an oriented cycle flow.

## Replay

```js
const rows=(()=>{
const B=[{"i":4,"j":0,"sign":-1,"w":"3/2","key":"0,4"},{"i":0,"j":8,"sign":1,"w":"-27/8","key":"0,8"},{"i":0,"j":9,"sign":1,"w":"-3/4","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"21/8","key":"0,10"},{"i":1,"j":4,"sign":1,"w":"-3/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":8,"j":2,"sign":-1,"w":"9/2","key":"2,8"},{"i":2,"j":10,"sign":1,"w":"-3/2","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":6,"j":4,"sign":-1,"w":"9/5","key":"4,6"},{"i":4,"j":12,"sign":1,"w":"-9/10","key":"4,12"},{"i":12,"j":6,"sign":-1,"w":"12/5","key":"6,12"},{"i":12,"j":8,"sign":-1,"w":"9/8","key":"8,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-15/4","key":"9,12"},{"i":12,"j":10,"sign":-1,"w":"9/8","key":"10,12"}],phase=[[180,-140],[60,-140],[710,-110],[410,-110],[830,-110],[912,-56],[824,-56],[448,-56],[710,-110],[512,-56],[830,-110],[540,-140]];
const mod=(a,p)=>(a%p+p)%p;
const n=B.map(e=>{const [a,b=1]=e.w.split('/').map(Number);return e.sign*40*a/b;});
return phase.map(([u,v],a)=>{
 const x=mod(3**a,520);let inv=1;while((x*inv)%520!==1)inv++;
 const D=B.map((_,i)=>{let r=mod(-inv*n[i],520),out=[];for(let z=r;z<=u;z+=520)if((z!==0||n[i]>=0)&&(z<u||v-40-n[i]>=0))out.push(z);return out;});
 const flow=new Int32Array(13),sol=[],z=[];
 function walk(i){if(i===B.length){if(flow.every(v=>v===0))sol.push(z.slice());return;}
 const {i:a,j:b}=B[i];for(const y of D[i]){flow[a]+=y;flow[b]-=y;z.push(y);walk(i+1);z.pop();flow[a]-=y;flow[b]+=y;}}
 walk(0);
 const fixed=B.map((_,i)=>new Set(sol.map(s=>s[i])).size===1);
 const sums=sol.map(y=>[y.reduce((a,b)=>a+b),y.filter(s=>s===u).length]);
 const cnt={};for(const [z] of sums)cnt[z]=(cnt[z]||0)+1;
 const A=sol.map((s,i)=>sol.map((t,j)=>{if(i===j)return 0;let deg=new Int32Array(13),edge=0;for(let k=0;k<B.length;k++)if(s[k]!==t[k]){edge++;deg[B[k].i]++;deg[B[k].j]++;}if(edge&&deg.every(x=>x===0||x===2)){
 const Q=[];for(let k=0;k<B.length;k++)if(s[k]!==t[k])Q.push(k);
 let seen=new Set([B[Q[0]].i]);for(let z=0;z<Q.length;z++)for(const k of Q){const {i,j}=B[k];if(seen.has(i)||seen.has(j)){seen.add(i);seen.add(j);}}
 return seen.size===edge?1:0;}return 0;}));
 return {a,total:sol.length,cnt,deg:A.map(a=>a.reduce((x,y)=>x+y)),free:fixed.flatMap((x,i)=>x?[]:[B[i].key])};
});
})();
const tally=rows.map(r=>r.total).join(",");
if(tally!=="1,1,8,1,1,1,9,1,2,1,1,1")throw Error("multiplicity");
for(const row of rows){
 const seq=Object.keys(row.cnt).map(Number).sort((a,b)=>a-b);
 if(row.cnt[seq[0]]!==1 || (seq.length>1&&seq[1]-seq[0]!==1040))throw Error("secondary gap");
}
console.log(rows);
```
