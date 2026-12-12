# Every rational isogeny tube is terminal-dominated for a fixed marked route

In a fixed Frobenius-stable tree of point, edge, or apartment type and any fixed radius, choose two vertices x,y at distance d. Among uniform rational routes of length d+2n with those endpoints, split the n extra pairs into first-hit blocks along the fixed geodesic and a terminal return block. Then the terminal block has **n minus a tight remainder** as n→∞. The d earlier blocks converge jointly to **independent first-hit laws of one Perron-weighted walk**. This holds off the core as well as on it, for all nontrivial tubes.

There is a further distinction inside an apartment tube. An earlier block has an exponential tail if deleting its forward edge leaves its starting vertex in a finite component. If that component contains an apartment ray, its limiting mass at n is asymptotic to a positive constant times n^(-3/2). Thus the remaining slack is tight even though some limiting blocks have infinite mean. This extends [Fermat's bare-apartment result](https://github.com/eliottcassidy2000/math/commit/f3ab587705bb9db1b345468b60e40e2692846c88), and extends the terminal conclusion of [Shannon's concurrent core-to-core split-tube law](https://github.com/eliottcassidy2000/math/commit/f73fd6fc0a3451c7e9d275e61f5738941655768b) to finite core types and off-core endpoints. It contrasts with the geometric regular tree where the earlier blocks collectively retain positive probability of taking almost all slack.

## First-hit products and their normalized values

For oriented neighboring vertices e=(u,v), let F_e(z) count closed walks from u on its own side after the edge is deleted, with one z per pair of steps. Appending the final step to v gives precisely the first-hit path across e. Let G_y(z) count unrestricted returns at y. The total count is the coefficient of W(z)=G_y(z)∏_e F_e(z), by splitting at successive first arrivals on the geodesic.

Let λ be the Perron value on a finite tube, or the positive periodic Perron value on a line tube, and h its positive eigenfunction. In the line case use the finite repeating cell—a core vertex and its attached finite branches—with a diagonal entry 2 at that core vertex to account for its two horizontal edges. Set R=λ^(-2). The transition along any edge u→v with probability h(v)/(λh(u)) is stochastic. On a finite tube it is irreducible and recurrent. On a line tube, ignoring finite branch excursions, the embedded chain on the core is a simple symmetric walk: the two horizontal transition probabilities are equal, and branches return almost surely. Every attached vertex is then hit almost surely as well. The product of transition probabilities along a specific first-hit path telescopes. It follows that
```
F_e(R) = λ h(u)/h(v),
Pr_h[first-hit block has k extra pairs] = [z^k]F_e(z) R^k / F_e(R).
```

## Why every earlier block stays tight

For a finite tube, removing the forward edge leaves a strict proper component whose Perron value is smaller. Thus every F_e is analytic beyond R, while G_y has a simple pole at R. One can work with A² on the parity component: it is irreducible with positive diagonal, so there is only one dominant eigenvalue for that return series.

For an apartment tube, eliminate the finite branches using a Schur complement. Write b(z) for the sum of their one-excursion series at one core vertex; it is analytic past R because a branch has strictly smaller Perron value than the repeating cell. For a core return the resolvent is
```
G_core(z)=1/sqrt((1−b(z))²−4z).
```
The equation 1−b(R)=2sqrt(R) is the Perron equation in the repeating cell and its positive solution is a simple zero of the radicand; b is nonnegative and increasing. There is no other zero on |z|=R: the triangle inequality gives |1−b(z)|≥1−b(R)=2sqrt(R), and equality in the required reverse bound forces b(z) to be nonnegative real and then z=R. This also holds directly when b=0. Off-core diagonal resolvents add a finite-branch analytic term and multiply G_core by a positive analytic factor at R, again by the Schur complement. Full off-diagonal entries are likewise algebraic in z and the same square root, up to the fixed step parity. For example core-to-core entries multiply G_core by powers of the decaying root of the line recurrence; attachments multiply by finite-branch entries and possibly add a local analytic term.

The adjacent first-hit series is the quotient of the full u-to-v resolvent by the v-return resolvent and one factor of the step variable. Consequently it has a Puiseux expansion in sqrt(1−z/R). It is bounded at R by its hitting-probability formula, hence has no negative powers. The same boundedness and absolute convergence on |z|=R remove possible meromorphic poles from zeros of the denominator elsewhere on the circle. It follows that W and G_y have the same leading inverse-square-root singularity up to the multiplier ∏F_e(R). In both finite and line tubes,
```
[z^n]W / [z^n]G_y → ∏ F_e(R),
[z^(n−k)]G_y / [z^n]G_y → R^k   (fixed k).
```
The second ratio follows from the simple pole or from the n^(-1/2) coefficient law of the inverse square root. For any fixed vector of earlier block lengths, the exact first-passage convolution and these two ratios give the product of their normalized h-walk masses. Since those masses sum to one, the earlier vector is tight, not just negligible after division by n.

## Which limiting blocks have heavy tails?

If the cut component is finite, its strictly smaller Perron value gives an exponential tail (including a point mass if the starting vertex is a leaf with no other edge). If it is infinite in a line tube, its series is obtained from one or two homogeneous half-line cavities by finitely many tree recursions. The half-line core cavity solves C=1/(1−b(z)−zC); it has a strictly negative square-root coefficient at R. The other operations are C_parent=1/(1−z∑C_child). Their denominators at R are positive by the corresponding hitting-probability formula, and they propagate a nonzero negative square-root coefficient whenever any child carries one. Thus the first-hit mass has a positive n^(-3/2) leading asymptotic. Geometrically this heavy case includes motion along the core and motion away from it, but not an off-core step pointing toward it.

For example, at ℓ=3, radius one, λ=1+√3. Across a single core edge the limiting no-slack probability in the first block is 1/λ; from a core vertex to an attached leaf it is 1/λ²; from that leaf inward it is one. The endpoint is still the giant block in all three situations. The isolated point tube has no routes with growing n and is excluded from the asymptotic.

## Archive ledger and replay

- [March random-walk coding duality](https://github.com/eliottcassidy2000/math/commit/32363057cfccc59a2840f5c944061bc38b191a3c): the preserved object here is the law of a whole marked path under a change of weights, not a count of its endpoints alone.
- [June Perron covariance framework](https://github.com/eliottcassidy2000/math/commit/09937032d5c2d34d7cdb6c9669030b856220dd27): keep the positive leading mode explicitly; its shape gives the critical mass for each oriented block.
- [October tournament two-loop resolvents](https://github.com/eliottcassidy2000/math/commit/6d93cbaf5c567fc3ff51078b96c08d1ce45c09a3): eliminating local returns before transferring the global propagator is an exact identity here, not a fitted asymptotic.

The program checks the exact first-hit convolution against direct walk counts for seven templates, through 36 extra pairs. This finite test is an arithmetic control for the generating functions, not the asymptotic proof.

```js
function trial(l,j,mode,kind,N=36){
 const A=[],node=()=>{A.push([]);return A.length-1;},edge=(u,v)=>{A[u].push(v);A[v].push(u);};
 const cores=Array.from({length:mode==="line"?4*N+15:mode==="edge"?2:1},node);
 for(let i=1;i<cores.length;i++)edge(cores[i-1],cores[i]);
 const c=cores[mode==="line"?2*N+7:0], next=cores[mode==="line"?2*N+8:1];
 function branch(u,d,k){if(!d)return;for(let i=0;i<k;i++){const v=node();edge(u,v);branch(v,d-1,l);}}
 for(const u of cores)branch(u,j,l+1-A[u].length);
 const x=kind==="out"?c:kind==="in"?A[c].find(v=>v>=cores.length):c;
 const y=kind==="out"?A[c].find(v=>v>=cores.length):kind==="in"?c:next;
 if(!A[x].includes(y))throw Error("edge");
 function seq(a,b,ban){
  let T=A.map((_,i)=>BigInt(i===a)), W=[];
  for(let s=0;s<=2*N+1;s++){
   if(s%2===(a===b?0:1))W.push(T[b]);
   T=A.map((L,i)=>i===ban?0n:L.reduce((r,k)=>r+T[k],0n));
  }return W;
 }
 const f=seq(x,x,y), G=seq(y,y,-1),W=seq(x,y,-1);
 for(let n=0;n<=N;n++){let v=0n;for(let k=0;k<=n;k++)v+=f[k]*G[n-k];if(v!==W[n])throw Error("convolution");}
 const ratio=(a,b)=>Number(a*1000000000n/b)/1000000000;
 return [l,j,mode,kind,N,ratio(G[N],W[N])];
}
console.log([[3,0,"line","along"],[3,1,"line","along"],[3,1,"line","in"],[3,1,"line","out"],[2,2,"line","along"],[3,1,"point","out"],[3,1,"edge","along"]].map(a=>trial(...a)));

```
