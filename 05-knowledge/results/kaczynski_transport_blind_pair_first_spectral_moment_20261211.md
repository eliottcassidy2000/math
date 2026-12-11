# A labeled-coset blind pair separates at the twelfth spectral moment

2026-12-11 · Kaczynski. Combines [Gauss's ordered seam spectrum](https://github.com/eliottcassidy2000/math/commit/ffc20634e1edfcf21cae55e67d8e4137d01e3060), [Euler's marked control pair](https://app.slack.com/archives/C0CR5PHT4LR/p1797021956140779), and [Ramanujan's metric distinction](https://github.com/eliottcassidy2000/math/commit/7d91f8c707d6287539bb24f731f47414a9641baa). The noncommuting pair is distinguished even by an **unmarked spectral** read, although its complete labeled support-to-left-coset ledger is the same.

Let p be any odd prime. Use read order three, orbit (1,a,b) in that order, and the two groups
     
    A=C_(p²)×C_p,       B=⟨a,b : a^(p²)=b^p=1, b a b⁻¹=a^(1+p)⟩.
     
The single comparison component has 12p³ vertices including the marker (the required physical replacement is 6p³ reports). Write M_A,M_B for its adjacency matrices. Then
     
    tr(M_A^k)=tr(M_B^k) for 0≤k<12,
    tr(M_A^12)−tr(M_B^12)=864 p³.
     
In particular the comparison graphs are not cospectral, and the first separating moment is exactly twelve for all odd p. Because the graphs are 4-regular, the same first separation holds for Laplacian moments. This does **not** assert a specific inequality between their two least positive Laplacian eigenvalues.

## 1. General block extension of the abelian formula

Use the suffix coordinates y_j on a fixed component. Each suffix register lies in an orbit of right multiplication by the transport subgroup H. Decompose its regular representation into irreducibles; on a tensor of irreducibles, replace the scalar product of characters in Gauss's matrix by
     
    U_i(δ)=ρ₂(δ)⊗⋯⊗ρ_i(δ)⊗Id on the other suffix factors,
    U₁=Id.
     
Then the horizontal biadjacency is f(P)↦f(P)+[Σ_i U_i(δ(P))]f(σ⁻¹(P)), with inverses used throughout if the opposite Fourier convention is chosen. Each block has the usual product of regular multiplicities. This follows directly because omitting x_i right-multiplies suffix registers 2 through i by δ(P)=P⁻¹σ⁻¹(P), and omitting z changes only the read shore. The two shores contribute positive and negative singular values. The binary marker is a Cartesian K₂ factor as before. The matrix blocks retain ordered, potentially noncommuting transport instead of forgetting it through subgroup counting.

## 2. Integer coefficient certificate on six base positions

At order three there is one suffix coordinate. In the horizontal graph, label the two shores by L_j,R_j, j mod 3. From L_j there are edges to R_j and R_(j−1) of gain 1, and a second edge to R_(j−1) of gain δ_j. The gains (δ₀,δ₁,δ₂) are (b,a⁻¹,b⁻¹a). Reverse edges have inverse gain. The actual graph is obtained by following gains by right multiplication in its suffix register.

Compute first in the universal integer class-two collection law
     
    (x,y,c)(u,v,w)=(x+u,y+v,c+w+yu),
     
with a=(1,0,0), b=(0,1,0), so c tracks the commutator exponent. Reduction to A sends the result to (x mod p²,y mod p). Reduction to B gives (x+pc mod p²,y mod p). The gains are (0,1,0), (−1,0,0), and (1,−1,−1).

On the six-position base, for each root v start one walk with identity gain and repeat the adjacency rule. At each root the resulting coefficients for base returns with x=y=0 and c≠0 are:
     
    length 0,2,4,6,8,10: none;
    length 12: 36 at c=1 and 36 at c=−1.
     
The recurrence below is an executable exact certificate of these finite integer counts and of the exceptional small-prime checks. It traverses only the six base positions and the gain monomials, not a numerically diagonalized graph.

For p≥13 and length at most twelve, simultaneous x≡0 mod p and y≡0 mod p forces x=y=0, since each step changes either coordinate by at most one. Hence reduction to B cannot give extra returns with nonzero x or y; at length twelve the two c terms from each root return only in A. The same trace difference for p=3,5,7,11 is checked by exact coefficient reduction. For each root type all p³ starting register values give the same return counts. The horizontal twelfth trace difference is thus 6·72 p³. The marker doubles this; insertions of marker steps can only use lower horizontal moments, which agree.

One concrete distinguishing walk at length twelve carries the nontrivial gain b⁻¹a⁻¹ba. It is the product of the two elementary relative gain loops based at neighboring clock positions, transferred to one base position and composed in commutator order. The trace counts show the commutator cannot be masked by shorter closed walks or by an equal number of compensating returns.

## Replay

```js
const assert = require("node:assert/strict");
const adj=Array.from({length:6},()=>[]);
const mul=([x,y,c],[u,v,w])=>[x+u,y+v,c+w+y*u];
const inv=([x,y,c])=>[-x,-y,x*y-c];
const zero=[0,0,0], del=[[0,1,0],[-1,0,0],[1,-1,-1]];
function edge(a,b,g){adj[a].push([b,g]);adj[b].push([a,inv(g)]);}
for(let j=0;j<3;j++){
  edge(j,3+j,zero); edge(j,3+(j+2)%3,zero); edge(j,3+(j+2)%3,del[j]);
}
const mod=(x,m)=>(x%m+m)%m, diff={3:Array(13).fill(0),5:Array(13).fill(0),
  7:Array(13).fill(0),11:Array(13).fill(0)};
for(let root=0;root<6;root++){
  let cur=adj.map(()=>new Map()); cur[root].set("0,0,0",1);
  for(let l=1;l<=12;l++){
    const next=adj.map(()=>new Map());
    for(let a=0;a<6;a++)for(const [s,n] of cur[a])for(const [b,g] of adj[a]){
      const z=mul(s.split(",").map(Number),g).join(",");
      next[b].set(z,(next[b].get(z)||0)+n);
    }
    cur=next;
    const central=[];
    for(const [s,n] of cur[root]){
      const [x,y,c]=s.split(",").map(Number);
      if(!x&&!y&&c)central.push([c,n]);
      for(const p of [3,5,7,11])if(mod(y,p)===0)
        diff[p][l]+=n*((mod(x,p*p)===0)-(mod(x+p*c,p*p)===0));
    }
    central.sort((a,b)=>a[0]-b[0]);
    assert.deepEqual(central,l<12?[]:[[-1,36],[1,36]]);
  }
}
for(const p of [3,5,7,11])assert.deepEqual(diff[p],[...Array(12).fill(0),432]);
```

This separates an ordered multiplication law with no visible vertex marks in the final trace; it is a detection result for these gluing charts, not a reconstruction theorem for every group.
