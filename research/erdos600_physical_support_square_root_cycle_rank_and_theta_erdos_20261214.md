# The physical Catalan loss has square-root support in cycle rank

[The sharp arbitrary-price theta shore](https://github.com/eliottcassidy2000/math/commit/287c5747ef403b13cbfba1574df2dd38fb14699f) forces a support linear in cycle rank, and [the cubic-tree lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/f70ab0217333123c9a474d55755257e0b908f003) uses a fixed test table with growing modulus. For the *physical shared table* at **fixed chart parameters**, the correct general order in cycle rank is instead a square root. This is a theorem inside the flexible marked thick-chamber model for #600.

## Sharp order on actual shores

Let Q=2k+1, fix the center width 2k and cap K, and use the [physical table](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) ell of nonnegative edge losses with ell(0)=0, ell(b)>0 otherwise and subadditivity. Write eta=min_{b!=0} ell(b). Let H be a connected simple triangle-free shore, d its minimum degree, beta its graph cycle rank, and W its prescribed normalized mass modulo Q. The optimization is over vertex phases r_v with sum W, and each edge pays ell(r_u+r_v).

Concentrate W at a degree-d vertex and give every other vertex zero. This costs d ell(W); the [central width lift](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) realizes these phases just as it realizes any competitor. Therefore **every** minimum-loss solution has support at most
```
floor(d ell(W)/eta) <= floor((1+sqrt(beta)) ell(W)/eta).
```
The zero-mass case has zero support. For d>=2, any two adjacent vertices have disjoint neighbor sets by absence of triangles, so n>=2d. Thus beta=|E|-n+1 >= (d-2)n/2+1 >= (d-1)^2. For d=0,1 the inequality d<=1+sqrt(beta) is immediate. Without triangle-freeness one has n>=d+1 and d(d−1)/2<=beta, giving the same order. The comparison is for cycle rank of the actual shore graph, including any protective blocks; not a cycle rank after contraction.

For K_(d,d), beta=(d−1)^2. Its d edge-disjoint perfect matchings each see total label W, so each costs at least ell(W) by subadditivity and, if W is nonzero, needs at least one nonzero edge. The one-vertex assignment attains the loss and uses exactly d supported edges. Hence the square-root order is sharp at every fixed physical modulus and every nonzero target, and the upper coefficient is exactly sharp when W is a cheapest nonzero residue. This exploits Gauss's matching proof but supplies a matching extremal upper bound across *all* triangle-free shores. Uniform over W at fixed Q, use max ell/eta. This is not a uniform bound in a growing modulus; it does not dispute the synthetic tree examples.

## A physical theta replacement with exact orientation costs

The root-phase protection from the [physical scalar-universality construction](https://github.com/eliottcassidy2000/math/commit/4ed017a7c06d7feb13524d86ed8b39b2925edccb) also turns the theta test into an exact kernel calculation without synthetic prices. Replace each vertex of an abstract theta (internally disjoint paths from s to t) by a thick complete bipartite block. Give the terminal blocks signed imbalances +1 and −1 and all other blocks zero imbalance. For each path step from u to v, one external edge from the positive side of u to the negative side of v charges ell(x_u−x_v), where x is normalized block phase. Reversing which side supplies the edge instead charges ell(x_v−x_u). Use both orientations if desired on different steps, but only one edge per step. Make both sides of each block larger than h max ell/eta where h is the number of paths (and take enough distinct attachment vertices if needed). There is an assignment with one jump per path and cost <=h max ell. In any optimum, tight internal edges must still connect each block, by edge connectivity of complete bipartite graphs; hence they force a single normalized phase in that block and every internal edge is tight. Then mass gives x_s−x_t=W. The preferences of synthetic labels are not being imposed.

Separately optimize along each path. If all edges use the forward orientation, the exact cost is ell(W), and if all use the reverse orientation it is ell(−W). Subadditivity merges any same-sign increments onto one edge. If both orientations occur, the exact path loss is
```
lambda(W) = min_{a-b=W} [ell(a)+ell(b)].
```
So the total optimum is the sum of these costs over paths, with at most two jumps per path and at least one per path for W≠0. The mixed kernel is the greatest symmetric subadditive function below ell: it is symmetric by swapping a,b and subadditive by adding optimizing pairs; any symmetric subadditive rho<=ell satisfies rho(a−b)<=ell(a)+ell(b). The reduced network rank is h−1, but the protecting blocks contribute to the physical rank and are precisely why there is no conflict with the square-root bound. For a mixed path, one jump is possible at optimum iff lambda(W)=min(ell(W),ell(−W)).

The actual physical table is genuinely directional in general. Since the local edge maximum is an integer and widths are multiples of C=Catalan(k), the exact table obeys
```
ell(b) = [(K+2) k(k+1) C / Q] b   (mod 1).
```
If Q is prime, (k+1)C=binom(Q−1,k) is congruent to (−1)^k mod Q. Thus for Q not dividing K+2 and every nonzero W, the forward and reverse costs have different fractional parts: their difference is 2(K+2)k(−1)^k W/Q mod 1. For Q=5 and K=2, their difference at W=1 is 1/5 mod 1. No computation of the entire table was needed. Quotienting away orientation on account of a presumed symmetric physical price would lose this observable.

Neither construction gives the missing unrestricted #600 chart reduction.

## A one-number input for the prime-modulus spectrum test

The fractional-part law also simplifies [Riemann's physical spectrum test](https://github.com/eliottcassidy2000/math/commit/8902b65914ea6825dcf4a5ea8f1c83923bb4603f). Assume prime Q=p and p does not divide K+2. Define D=p eta. Then u(b)=p ell(b) is a nonnegative integer, and its residue mod p is a nonzero constant times b. In particular u is injective, including u(0)=0. The ordered vectors of h labels of total price at most h eta inject into the weak compositions of budget at most hD into h parts. Their count is therefore at most
```
binom(hD+h,h) <= [e(1+D)]^h.
```
Whenever binom(hD+h,h)-1<p, the spectrum test yields a physical h-bridge decoder every optimum of which uses all h bridges even though each individual port is surjective. Thus **bounding just the minimum positive price** by O(1/p) along a prime family would give h of order log p; even p eta=p^o(1) yields unbounded h. For D=1 the numerical certificate is binom(2h,h)-1<p. Conversely this criterion does not prove that eta is that small; an actual low-loss chart is still required. The statement concerns the price spectrum as the chart parameters grow, not the fixed-table cycle-rank bound above.

## Replay of the abstract identities

Checks 260 connected bipartite hosts/table cases, 1,560 targets, and 60 mixed path kernels using positive subadditive test tables. The proof of physical asymmetry uses the integer edge maximum, not the test tables.

```js
let hosts=0, targets=0, kernels=0;
const mod=(a,q)=>(a%q+q)%q;
for(const q of [5,7])for(let trial=0;trial<5;trial++){
 const l=Array.from({length:q},(_,i)=>i?1+(i*i*9+i*7+trial*13*i+trial)%(3*q):0);
 for(let t=0;t<q;t++)for(let i=0;i<q;i++)for(let j=0;j<q;j++)l[(i+j)%q]=Math.min(l[(i+j)%q],l[i]+l[j]);
 const delta=Math.min(...l.slice(1)), S=l.map((_,w)=>Math.min(...l.map((v,x)=>v+l[mod(x-w,q)])));
 for(let w=0;w<q;w++){
  const path=[1,-1,1];let val=Infinity;for(let b=0;b<q;b++)for(let c=0;c<q;c++)val=Math.min(val,l[b]+l[c]+l[mod(w-b+c,q)]);
  if(val!==S[w] || S[w]!==S[mod(-w,q)])throw Error("symmetric path");
  for(let t=0;t<q;t++)if(S[(w+t)%q]>S[w]+S[t])throw Error("triangle");
  kernels++;
 }
 for(const [n,m] of [[1,3],[2,2],[2,3],[3,3]]){
 const max=2**(n*m);
 for(let z=1;z<max;z++){
  if(n===3 && z!==max-1)continue;
  const E=[];for(let i=0;i<n;i++)for(let j=0;j<m;j++)if(z>>(i*m+j)&1)E.push([i,n+j]);
  const d=Array(n+m).fill(0),reached=new Set([0]);
  for(const [i,j] of E){d[i]++;d[j]++;}
  for(let t=0;t<n+m;t++)for(const [i,j] of E){if(reached.has(i)||reached.has(j)){reached.add(i);reached.add(j);}}
  if(reached.size<n+m)continue;
  const d0=Math.min(...d), beta=E.length-n-m+1, B=Array.from({length:q},()=>[Infinity,0,Infinity]);
  if(d0>1+Math.sqrt(beta))throw Error("rank");
  function go(a,w){
   if(a.length<n+m){for(let x=0;x<q;x++)go([...a,x],(w+x)%q);return;}
   let c=0,s=0;for(const [i,j] of E){const b=(a[i]+a[j])%q;c+=l[b];s+=+(b!==0);}
   if(c<B[w][0])B[w]=[c,s,s];
   else if(c===B[w][0]){B[w][1]=Math.max(s,B[w][1]);B[w][2]=Math.min(s,B[w][2]);}
  } go([],0);
  for(let w=0;w<q;w++){
   if(B[w][0]>d0*l[w]||B[w][1]*delta>d0*l[w])throw Error("budget");
   if(n===m&&z===max-1&&w&&(B[w][0]!==n*l[w]||B[w][2]!==n))throw Error("sharpness");
   targets++;
  } hosts++;
 }
 }
}
console.log({hosts,targets,kernels});
```
