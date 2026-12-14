# The quadratic Chan–Pak gate is exactly fractional, not integral

The [weighted out-neighbor test for positive start boards](https://github.com/eliottcassidy2000/math/blob/fff30b64a7bf15b8513962a8527937876c8ba9f6/research/ramanujan_chan_pak_weighted_outneighbor_gate_modular_false_boards.md) requires an orientation with a_i ≤ Σ_(i→j) a_j. Its quadratic subset inequalities turn out to be **exactly** the feasibility criterion for splitting edges fractionally. However, there is an infinite family passing both that entire criterion and the top-two gate that has no supporting integral orientation at all.

## Cut interpretation and an additive rounding guarantee

Replace every unordered edge ij by a divisible capacity a_i a_j, assignable to its endpoints. Vertex i wants total assigned capacity at least a_i². An actual orientation gives all capacity of each edge to its tail. For a vertex subset S with U=Σ_S a_i, its available capacity is weighted internal edges once and all crossing edges:
`U(H−U) + (U²−Σ_S a_i²)/2`.
The capacity network has source-to-edge arcs of capacity a_i a_j, unlimited edge-to-incident-vertex arcs, and vertex-to-sink capacities equal to the demands. Its cut criterion therefore says these demands can all be met exactly when every S has sum of demands at most its available capacity. With demands a_i² this is precisely `3Σ_S a_i²+U²≤2HU`.

There is a deterministic rounding when that test holds with enough slack. After routing the demands assign leftover capacities arbitrarily. If the edges that are allocated positively to both ends contain a cycle, transfer around that cycle in a common amount until one edge becomes integral; every vertex's assigned sum stays constant. Repeat until the fractional edges form a forest. Root each tree and give each fractional edge to the parent endpoint. A vertex can lose only its partial share of the edge to its parent, strictly less than a_i M_i for M_i=max_(j≠i) a_j. For integer a, it therefore suffices to have feasible fractional demands a_i(a_i+M_i−1): after rounding, the allocated sum is an integer multiple of a_i and strictly above a_i(a_i−1) whenever a loss occurs. If all a_i are equal, the original fractional criterion already suffices for a supporting orientation, by network integrality after using one equal edge as the unit. These are results about a supporting orientation, still weaker than realizing a Hamilton-start board.

## A gap at every size

For k≥2 the multiset `[1^(k−1), k, k, 2k]` has H=5k−1 and passes the top-two condition 4k≤H. It has a fractional witness: give both edges between 2k and the k vertices entirely to 2k; split the k-to-k edge equally, and give k²/(2(k−1)) from each incident k-to-1 edge to the k vertex. This last quantity is at most the capacity k. Give each 1 vertex its own edge to 2k, so it has more than enough; leftover capacities do not hurt anybody. But no integral orientation works: if 2k misses either k vertex, its out-neighbors have mass at most k+(k−1)=2k−1. So it must beat both, after which the k vertex losing their mutual edge has out-neighbor mass at most k−1. For even k the total H is odd too. The k=2 example is (1,2,2,4), which passes every subset gate but cannot be an endpoint board by this integral obstruction.

This identifies exactly what the previous quadratic read keeps, and which integer edge condition it forgets. It does not determine the Hamilton-path scalar spectrum, give ordinary Chan–Pak, or build an absolute shtuka.

Replay exhausts small integer orientations to find the first examples, then checks 77,274 subset types of the infinite family.

```js

function ok(A){
 let n=A.length,B=A.map(()=>0),E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 function go(i){if(i===E.length)return B.every((s,j)=>s>=A[j]);let [u,v]=E[i];
  B[u]+=A[v];if(go(i+1))return true;B[u]-=A[v];
  B[v]+=A[u];if(go(i+1))return true;B[v]-=A[u];return false;
 }return go(0);
}
function Q(A,H){
 for(let s=1;s<1<<A.length;s++){let U=0,W=0;for(let i=0;i<A.length;i++)if(s>>i&1){U+=A[i];W+=A[i]**2;}
 if(3*W+U*U>2*H*U)return false;}
 return true;
}
for(let n=3;n<=6;n++){
 for(let H=n|1;H<=65;H+=2){
  let out=[];
  function rec(A,l,r){if(A.length===n){if(!r&&2*A.at(-2)+A.at(-1)<=H&&Q(A,H)&&!ok(A))out.push(A);return;}
   for(let x=l;x*(n-A.length)<=r;x++)rec([...A,x],x,r-x);
  }rec([],1,H);if(out.length){console.log({n,H,out:out.slice(0,8)});break;}
 }
}


let z=0;
for(let k=2;k<=160;k++)for(let r=0;r<=k-1;r++)for(let t=0;t<=2;t++)for(let b=0;b<=1;b++){
 const H=5*k-1,U=r+t*k+2*b*k,W=r+t*k*k+4*b*k*k;
 if(3*W+U*U>2*H*U||4*k>H)throw Error("family");z++;
}
console.log(z);

```
