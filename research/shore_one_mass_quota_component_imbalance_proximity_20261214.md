# One mass quota replaces pair half-unit proximity by component imbalance

**PROVED for signed pair equalities with integer bounds and one integer total.** Start with the [tight signed-pair rounding atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/3f28049d3f6a26b8c8f7213a6ad37cefa03dbe17) and the [marked shore mass](https://github.com/eliottcassidy2000/math/commit/b15b3a9b350783d57f96908f079d18bee3db3704). Without the mass row, the pair-only half-unit proximity theorem applies. With one total, even two equality paths can force a linear displacement. There is nevertheless a bound in terms of the largest component's contribution to the total, rather than the number of variables.

Consider a finite system of equations σ_i x_i+σ_j x_j=d_ij, with signs ±1 and integer right sides, and finite integer unary bounds. Add one equality Σ_i w_i x_i=W with integer w_i and W, and minimize a linear cost. Assume an integer feasible assignment exists. For each free component of the pair equations, choose a root t_j and write its coordinates as ε_i t_j+b_i, with ε_i=±1 and b_i integer. Let a_j=Σ_{i in component j} ε_i w_i and Δ=max |a_j|. If all a_j are zero, the total does not constrain the free roots, and an optimal integral root vertex exists. Otherwise, for **any** LP-optimal vertex z in root coordinates, some integer optimum x satisfies
```
Σ_j |x_j−z_j| < 2Δ+1.
```
In particular every physical coordinate differs by less than 2Δ+1 at that optimum. The sum bound is on free **root coordinates**, not on all original coordinates. With w_i=1 the a_j are signed component size imbalances; large balanced components do not enlarge the bound.

**Reduction.** Propagate along a spanning tree as in the signed shore decoder. Any cycle equation either adds no restriction (by consistency) or pins twice the root to an integer; a pinned half-integer root not itself integral would contradict integer feasibility. Drop all pinned components. The integer unary bounds on each free signed root give an integer interval. The mass equality becomes a·t=W' with integer W'. An LP vertex of this one-row slice of an integer box has at most one noninteger coordinate: two coordinates strictly inside their intervals would permit a box-preserving nonzero perturbation orthogonal to a. Costs on roots remain linear.

**Exchange proof.** Among integer minimizers choose x with minimum distance in root ℓ¹ to z. For each j form floor(|x_j−z_j|) copies of the signed step sign(x_j−z_j) a_j. No nonempty subcollection can sum to zero. If one did, the corresponding integer vector v of unit root displacements would satisfy a·v=0. Both z+v and x−v lie coordinatewise between z and x, hence are box-feasible. The LP optimum implies c·v≥0, so x−v is no dearer, integral, and strictly nearer to z. Contradiction.

The sum of the listed steps has absolute value strictly less than Δ, because a·(x−z)=0 and only one coordinate can have a fractional remainder. All step magnitudes are at most Δ. Order steps by choosing a step opposite the sign of the current prefix whenever possible. If no such step remains, the remaining prefixes move monotonically to the terminal sum. Thus all integer prefixes lie in [−Δ,Δ]. They must be distinct, since a repetition yields a forbidden zero-sum block. There are at most 2Δ steps. The one fractional distance adds strictly less than one, proving the claim. This exchange uses no subadditivity or graph degree assumption.

**Sharp order, already with two paths.** For integer b≥3, take one path of b−1 equal coordinates u and one path of b equal coordinates v, each with unary bounds [0,b]. Use a single unweighted total (b−1)u+bv=(b−1)² and minimize u. The LP optimum is (0,b−2+1/b). The only integral optimum is (b−1,0): reduction mod b forces u≡b−1 and v≥0 forces u≤b−1. Here Δ=b, and the displacement in the first root is b−1. An arbitrarily long distance can occur even with no cycle in the equality graph and just one global row. This is a marked equality-submodel; no proximity theorem is claimed for general signed pair inequalities with a mass row or for the unrestricted Erdős #600 chart.

**Replay (Node.js).** Enumerate the LP vertices and integer minimizers by root in 1,399 feasible bounded signed quota systems; verify the bound with the rational denominator cleared.

```js
let seed=20261214,checks=0;
const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%n;
for(let it=0;it<1400;it++){
 const n=2+rnd(4),A=Array.from({length:n},()=>rnd(13)-6),U=Array.from({length:n},()=>1+rnd(4)),
       C=Array.from({length:n},()=>rnd(9)-4),D=Math.max(...A.map(Math.abs));
 if(!D)continue;
 const dot=(u,v)=>u.reduce((z,x,i)=>z+x*v[i],0);
 const W=dot(A,U.map(u=>rnd(u+1)));
 let z=null,den=1;
 for(let m=0;m<2**n;m++)for(let k=0;k<n;k++)if(A[k]){
  const x=U.map((u,i)=>i!==k&&(m>>i&1)?u:0),d=Math.abs(A[k]),y=x.map(u=>u*d);
  y[k]=(W-dot(A,x))*Math.sign(A[k]);
  if(y[k]<0||y[k]>d*U[k])continue;
  if(z===null || dot(C,y)*den<dot(C,z)*d){z=y;den=d;}
 }
 let best=Infinity,dist=Infinity;
 const bound=U.reduce((a,b)=>a*(b+1),1);
 for(let j=0;j<bound;j++){
  let k=j;const x=U.map(u=>{const r=k%(u+1);k=Math.floor(k/(u+1));return r;});
  if(dot(A,x)!==W)continue;
  const v=dot(C,x),d=x.reduce((u,t,i)=>u+Math.abs(t*den-z[i]),0);
  if(v<best){best=v;dist=d;}else if(v===best)dist=Math.min(dist,d);
 }
 if(dist>=(2*D+1)*den)throw Error(JSON.stringify({A,U,C,W,z,den,dist}));
 checks++;
}
console.log(checks);
```
