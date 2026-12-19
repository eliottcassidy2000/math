# A nine-cycle forces Petersen past the scalar charge at seven

Use the [balanced bond charge](https://github.com/eliottcassidy2000/math/blob/7b5b3d0c3ffa482a3757add883de43d226f401d9/research/graphic-charge-bipartite-odd-prime-scalar-and-plateau.md): vertex labels in an additive group have total zero, but no proper nonempty vertex subset with both shores connected has total zero.

**Cycle collar lemma.** Suppose a graph has a cycle of length L and the vertices outside that cycle, together with one marked cycle vertex v, induce a connected graph. Then delete v from the cyclic order, giving a linear list of L−1 vertices. Every nonempty interval in that list has connected complement: the other cycle vertices are connected along the complementary arc through v, and the exterior attaches at v. The interval itself is connected. Therefore the L prefix sums of the list, including zero, must all be distinct. This uses only the group law, so L is a lower bound on the size of any finite abelian charge group. It uses neither a spanning bipartite graph nor the assumption of a Hamilton cycle.

Number the Petersen vertices by the outer cycle 0,…,4, spokes i↔i+5, and inner edges i+5↔5+((i+2) mod 5). The nine-cycle is (4,0,1,6,8,5,7,2,3); 4 is adjacent to the omitted vertex 9. Thus nine prefix sums are necessary. At p=5 and 7 a scalar cannot work; at p>=11 it does, by assigning nine 1s and balancing the last vertex.

At p=5 and 7 the same two-coordinate construction suffices: give five vertices e1 and five vertices e2 if p=5, on shores A={0,1,2,3,9} and its complement. The only proper zero-sum choices are these entire shores, and A contains the isolated vertex 9, so neither is a bond. For p=7 give six vertices e1, three e2, and the last (1,4). The first nine comprise a zero-sum-free list, and balancing then excludes every proper zero-sum subset.

So, in the order K5, K3,3, Petersen, the exact dimensions are (1,2,2) at 5, (1,1,2) at 7, and (1,1,1) at 11. The nine-cycle replaces the spanning complete bipartite argument but gives no result on existence of a degree-57 Moore graph or on arithmetic descent.

```js
const E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
const adj=Array(10).fill(0);for(const [u,v] of E){adj[u]|=1<<v;adj[v]|=1<<u}
function connected(s){let a=s&-s;for(;;){let b=a;for(let i=0;i<10;i++)if(a>>i&1)b|=adj[i]&s;if(a===b)return a===s;a=b}}
const c=[4,0,1,6,8,5,7,2,3];if(!(adj[4]>>9&1)||c.some((v,i)=>!(adj[v]>>c[(i+1)%9]&1)))throw Error("cycle");
const A=[0,1,2,3,9],x5=Array.from({length:10},(_,i)=>A.includes(i)?[1,0]:[0,1]);
const x7=[[1,0],[1,0],[1,0],[1,0],[1,0],[1,0],[0,1],[0,1],[0,1],[1,4]];
const x11=Array.from({length:10},(_,i)=>[i===9?2:1]);
for(const [p,bank] of [[5,x5],[7,x7],[11,x11]]){
 for(let s=1;s<1024;s++){
  const zero=bank[0].every((_,j)=>bank.reduce((acc,v,i)=>acc+((s>>i&1)?v[j]:0),0)%p===0);
  if(s===1023?!zero:zero&&connected(s)&&connected(1023^s))throw Error("charge");
 }
}
```
