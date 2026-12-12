# Least common Smith height is NP-complete for two depth-one primes

[Kaczynski's many-prime construction](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1) encodes one required adjacency per prime. The [two-prime caterpillar criterion](https://github.com/eliottcassidy2000/math/commit/f8e0d8e2eeeded5f118f07831a4fe094358130f8) decides zero excess efficiently. The threshold for **positive** excess is different: it is NP-complete to decide whether a common order has height at most a given integer, already for exactly two varying primes, with every mark of depth one and each cheaper residue occurring in at most two packets.

## The expensive-side locking lemma

For the two occupied residue coordinates, an order with run counts \(R_p,R_q\) has height \(p^{2R_p-1}q^{2R_q-1}\). Choose \(q>p^3\). In any minimum-height order every \(q\)-residue occurs in one contiguous block.

Indeed, if a \(q\)-residue has two or more runs, remove one complete run and insert it immediately after a different run of that value. This reduces the number of \(q\)-runs by at least one and does not split any intervening run: insertion occurs at a run boundary. Removing a block adds at most one new \(p\)-switch, and inserting it adds at most two more, since the internal order of the moved block is unchanged. Root and terminal costs for depth one are already covered by the run-count formula. The height improves by at least a factor \(q^2/p^6>1\). This proves the locking lemma with a **constant price ratio**, not a price encoding an exponentially large prime.

## Reduction and the exact gap

Given a simple undirected graph \(G\) on \(v\ge2\) vertices, create one expensive \(q\)-residue \(q_u\) per vertex. Give each edge \(uv\) a private cheap \(p\)-residue \(p_{uv}\), used in two packets \((p_{uv},q_u),(p_{uv},q_v)\). Also give each vertex one private cheap leaf packet. Let \(N=2|E(G)|+v\) be the packet count. Use a prime \(p\) with enough distinct residues and then \(q>p^3\). Both can be found by trial division in deterministic polynomial time in the graph size: Bertrand guarantees \(p=O(v+|E|)\) and \(q\le 2p^3\). CRT realizes every packet by an integer and its description is polynomial in input size.

The expensive blocks can be ordered exactly as the vertices of \(G\). Inside any one block all cheap labels are distinct. At a boundary between two successive expensive blocks one can save a \(p\)-switch precisely when their vertices are adjacent in \(G\), by putting the shared cheap edge label at the boundary. These savings can all be taken simultaneously: two neighboring boundaries touching the same block use **different** cheap labels, because their other expensive endpoints differ and the original graph is simple. Place these labels at the two ends of the block, when needed, and fill the middle arbitrarily.

Let \(\rho(G)\) be the smallest number of vertex-disjoint paths covering \(G\), counting a singleton as a path. An arbitrary vertex order breaks into paths at nonadjacent successive vertices, and any path cover can be concatenated into an order. Therefore the largest number of successful boundaries is exactly \(v-\rho(G)\). The true optimum is
\[
        q^{2v-1}\,p^{\,2(N-v+\rho(G))-1}.
\]
Consequently its value is at most \(q^{2v-1}p^{2N-2v+1}\) if and only if the graph has a Hamilton path; otherwise the optimum is larger by at least a factor \(p^2\). An order is a polynomial-size certificate and the exponents/product comparison are polynomial to compute, proving NP-completeness.

This does not contradict the caterpillar test: the threshold in the reduction is usually above the product of the separate local minima. Nor does it contradict the degree-two expensive-side trace formula: here the cheap side has degree at most two, while the expensive side has degree depending on the input graph.

## Exact order replay

The finite fixture uses a price ratio of four, already enough by the locking lemma, without choosing actual primes. It computes the full packet-order optimum by subset DP, compares with the independent vertex-order computation, and covers 453 small graphs within its packet bound.

```js
function replay(){
 let graphs=0,yes=0,no=0;
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
 for(let n=2;n<=5;n++){
   const A=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)A.push([u,v]);
   for(let M=0;M<1<<A.length;M++){
     if(n+2*pop(M)>13)continue;
     const X=A.filter((_,i)=>(M>>i)&1),L=Array.from({length:n},()=>Array(n).fill(false));
     const packets=Array.from({length:n},(_,i)=>[i,i]);
     X.forEach(([u,v],i)=>{L[u][v]=L[v][u]=true;packets.push([n+i,u],[n+i,v]);});
     let opt=-1;
     function perm(p,B,k){
       if(p.length===n){opt=Math.max(opt,k);return;}
       for(let i=0;i<n;i++)if(!((B>>i)&1))perm([...p,i],B|1<<i,k+(p.length?+L[p.at(-1)][i]:0));
     }
     perm([],0,0);
     const N=packets.length,H=4,S=1<<N,C=new Uint16Array(S*N);C.fill(65535);
     for(let i=0;i<N;i++)C[(1<<i)*N+i]=0;
     for(let m=1;m<S;m++)for(let i=0;i<N;i++)if(((m>>i)&1)&&C[m*N+i]!==65535)
       for(let j=0;j<N;j++)if(!((m>>j)&1)){
         const val=C[m*N+i]+(packets[i][0]!==packets[j][0])+H*(packets[i][1]!==packets[j][1]);
         const idx=(m|1<<j)*N+j;
         if(val<C[idx])C[idx]=val;
       }
     const got=Math.min(...C.slice((S-1)*N)),want=H*(n-1)+N-1-opt;
     if(got!==want)throw Error(JSON.stringify({n,M,got,want}));
     graphs++;if(opt===n-1)yes++;else no++;
   }
 }
 return {graphs,yes,no};
}
console.log(replay());
```
