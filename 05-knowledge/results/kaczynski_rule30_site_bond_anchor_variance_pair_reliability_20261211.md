# The first non-Poisson variance correction of Rule 30 island anchors

2026-12-11. Continue [Gauss's site–bond birth process](gauss_rule30_joint_site_bond_poisson_birth_sheet_20261211.md) using the same independent thinning, not live Rule 30 cells. Let \(Z\) count the nonplanar eight-site **anchor events** on a large square with \(N\) sites, including events when the anchor is not isolated. Then whenever \(p,q>0,\ pq\to0\),
\[
 \operatorname{Var}Z-\mathbb EZ
   \sim 2N p^{11}q^{16}(2-q)^2.
\]
The positive correction is entirely from vertically adjacent anchors. It can go to zero in the critical window, where the leading Poisson conclusion is unchanged. This is not a genus variance correction: larger components may already matter at the correction scale.

Two vertical-neighbor anchors share five sites. Use the parts \(L=((0,0),(-1,2),(0,2),(1,2))\) and \(R=((-1,1),(0,1),(1,1),(0,3))\) of the first anchor, with consecutive-row bonds at horizontal distance at most one. The resulting matrix is \(1110,1101,1111,0111\), as in Gauss's chart. For the two anchors, union each of the six minimal masks with each of the other six, then discard supersets. On their 20 candidate bonds the **four** surviving masks have 14 shared compulsory bonds. The other four relevant bonds split into two pairs: each minimal mask is the compulsory block plus one from each pair. Two candidate bonds are irrelevant. Hence the exact joint bond probability is \(q^{14}(2q-q^2)^2=q^{16}(2-q)^2\).

For all other overlapping translates, the table \((dx,dt;\text{shared sites},\text{least union bonds})\), choosing one direction per unordered pair, is
\[
\begin{array}{c|rrrrrrrrrr}
(dx,dt)&(-2,1)&(-1,1)&(-1,2)&(0,2)&(0,3)&(1,0)&(1,1)&(1,2)&(2,0)&(2,1)\\
\text{sites}&1&4&2&2&1&4&4&2&2&1\\
\text{bonds}&22&18&21&21&22&18&18&21&21&22 .
\end{array}
\]
Their joint probabilities together are \(O(p^{12}q^{18})\) per anchor. Disjoint supports give independent events.

For the variance calculation write \(r=p^8R(q)\), \(R(q)=q^{11}(6-6q+q^2)\). The diagonal subtraction and the product subtractions for the bounded overlap set cost \(O(Nr^2)\). Nonvertical overlap contributions cost \(O(Np^{12}q^{18})\). Both are \(o(Np^{11}q^{16})\) when \(pq\to0\). There are \(N+O(\sqrt N)\) vertical unordered pairs, each contributing twice its covariance, proving the formula uniformly even when one thinning parameter stays bounded away from zero.

## Exact replay

```js

const L=[[0,0],[-1,2],[0,2],[1,2]],R=[[-1,1],[0,1],[1,1],[0,3]],A=L.concat(R);
const M=["1110","1101","1111","0111"].map(s=>[...s].map(Number)), masks=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(M[a][b]){
 let u=[],z=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==a&&j!==b)
   (M[i][j]?u:z).push([i,j]);
 if(z.length===1){let [[i,j]]=z;if(M[i][b]&&M[a][j])masks.push(u.concat([[i,b],[a,b],[a,j]]));}
}
const off=(a,x,y)=>[a[0]+x,a[1]+y],key=(a,b)=>[a.join(),b.join()].sort().join(";");
const edge=(m,x,y)=>m.map(([i,j])=>key(off(L[i],x,y),off(R[j],x,y)));
const pop=x=>x.toString(2).replaceAll("0","").length, Z=new Set(A.map(String)),table=[];
for(let x=-2;x<=2;x++)for(let y=0;y<=3;y++)if(y||x>0){
 let v=A.filter(a=>Z.has(off(a,x,y).join())).length;if(!v)continue;
 let E=[...new Set(masks.flatMap(m=>edge(m,0,0).concat(edge(m,x,y))))];
 const bits=S=>S.reduce((s,u)=>s|1<<E.indexOf(u),0);
 let set=new Set;for(let a of masks)for(let b of masks)set.add(bits(edge(a,0,0).concat(edge(b,x,y))));
 let U=[...set],k=Math.min(...U.map(pop));table.push([x,y,v,k]);
 if(x===0&&y===1){
   let V=U.filter(a=>!U.some(b=>a!==b&&(a&b)===b)),C=V.reduce((a,b)=>a&b);
   let W=V.map(a=>a^C).sort((a,b)=>a-b);
   if(E.length!==20||pop(C)!==14||W.join()!=="2056,16392,264192,278528")throw Error("pair chart");
 }
}
if(JSON.stringify(table)!==JSON.stringify([[-2,1,1,22],[-1,1,4,18],[-1,2,2,21],[0,1,5,16],[0,2,2,21],[0,3,1,22],[1,0,4,18],[1,1,4,18],[1,2,2,21],[2,0,2,21],[2,1,1,22]]))throw Error("table");

```
