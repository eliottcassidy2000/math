# One wheel chart: overlapping spans close by cycles, without radius sectors

This follows the [four-interval state](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md), the [one-span inverse](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md), and the [disjoint-span envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md). This is the coupled inverse inside **one fixed admissible residue chart**. The chart union is not compressed here.

## Keep the positive-driver lower bound as a second edge

Fix residues 0≤r_j<W of the signed perturbations δ_j of positive half-gaps d_j, a wheel phase 0≤a<W for the radius k=Wq+a, and write δ_j=r_j+W(z_j−z_{j−1}). The original bounds −k≤δ_j≤k and d_j+δ_j≥1 give **three** difference-constraint edges with weights

    j−1 → j : q + floor((a−r_j)/W)
    j → j−1 : q + floor((a+r_j)/W)
    j → j−1 : floor((d_j+r_j−1)/W).

Do not merge the parallel lower-bound edges. They are the two affine faces of the same physical boundary. This keeps all saturation sectors implicit. For every interval [i,j] of prefix indices, a bound L≤Σ_(i<h≤j)δ_h≤U gives a pair of fixed-weight edges by subtracting Σr_h and dividing the bounds outward into the set of admissible integers: ceiling on L, floor on U. The intervals can overlap arbitrarily. Exact totals are the special case L=U. A wheel admissibility check depends only on the chart, not on z.

A directed cycle of weight C+Sq, with S its number of radius edges, requires C+Sq≥0 because the z increments telescope. Conversely if all directed cycles are nonnegative, shortest-path potentials from a new zero-cost source are integer at integer q; subtract their value at index 0 to recover the anchored perturbations. Thus the first q≥0 is the maximum of 0 and ceil(−C/S) over cycles with S>0, unless a negative S=0 cycle makes the chart impossible. A simple cycle suffices. The replay collects, for each starting vertex, walk length ≤n and number S, the smallest closed-walk intercept. This is polynomial in graph size and avoids scanning q or its saturation points. Non-simple closed walks impose no additional restriction because they decompose into cycles. To obtain the least k, find this first q at phase W−1, then binary-search phase within just that block. For the union over charts one can minimize the answers; this does not claim the polynomial chart compression of the disjoint case.

Concrete shared-wheel example: W=3, d=(15,15,15), r=(0,0,0), and choose a nonzero missed residue. The two interval demands δ1+δ2≥12 and δ2+δ3≤−12 separately require radius 6. Together they require 12: subtract to get δ1−δ3≥24, with equality attained at (12,0,−12). The overlap forces a cost neither marginal sees. The code tests 2,048 exact small fixed-chart, fixed-phase instances against direct enumeration.

## One arbitrary aggregate signed comparison also works

Any additional **single** linear inequality in the δ_j (for example a shared signed margin across windows) can be retained alongside all these overlaps. Allow q and z to be real in the displayed difference constraints; minimize q≥0 subject also to the signed inequality. If this LP has a finite optimal q*, the first integer q is **ceil(q*)**. Indeed, enlarge q* to its ceiling, keeping the exhibited real z feasible. At that integer q, all difference bounds are integral. For any common θ∈[0,1), the simultaneous rounding z_i(θ)=floor(z_i+θ) preserves every edge inequality: x≤y+c with c integer implies floor(x+θ)≤floor(y+θ)+c. If z_0=0, the anchor stays fixed. The mean rounded z is the original z, so at least one θ keeps the one signed score at or above its original bound. Try the finitely many fractional breakpoints to extract a witness. It is the **same phase on every coordinate** that matters.

This does not extend automatically to multiple unrelated signed requirements: x,y∈[0,1] with x+y=1 and both x−y≥0 and y−x≥0 has a real solution but no integer one. Here x,y can be viewed as consecutive potential increments, so the equality is itself an exact span. Nor does wheel-admissibility produce a consecutive-prime block or resolve Gilbreath. In particular signed-fold regime conditions are additional constraints unless they already have one of the forms above.

## Replay (JavaScript)
```js
const mod=(x,W)=>(x%W+W)%W;
function edges(d,r,W,sp,a){
  let E=[];
  const P=[0];for(const x of r)P.push(P.at(-1)+x);
  for(let j=0;j<d.length;j++){
    E.push([j,j+1,Math.floor((a-r[j])/W),1],
           [j+1,j,Math.floor((a+r[j])/W),1],
           [j+1,j,Math.floor((d[j]+r[j]-1)/W),0]);
  }
  for(const [i,j,L,U] of sp){
    if(U<Infinity)E.push([i,j,Math.floor((U-P[j]+P[i])/W),0]);
    if(L>-Infinity)E.push([j,i,-Math.ceil((L-P[j]+P[i])/W),0]);
  }return E;
}
function firstSector(n,E){
  let q=0;
  for(let v=0;v<n;v++){
    let D=Array.from({length:n},()=>Array(n+1).fill(Infinity));D[v][0]=0;
    for(let len=1;len<=n;len++){
      let F=Array.from({length:n},()=>Array(n+1).fill(Infinity));
      for(const [a,b,c,s] of E)for(let j=0;j<=len-s;j++)
        F[b][j+s]=Math.min(F[b][j+s],D[a][j]+c);
      D=F;
      for(let j=0;j<=len;j++)if(D[v][j]<0){
        if(j===0)return Infinity;
        q=Math.max(q,Math.ceil(-D[v][j]/j));
      }
    }
  }
  return q;
}
function first(d,r,W,sp,a=W-1){return firstSector(d.length+1,edges(d,r,W,sp,a));}
function brute(d,r,W,sp,limit,a=W-1){
 for(let q=0;q<=limit;q++){
  let k=W*q+a,P=[0];
  function rec(j){
   if(j===d.length)return true;
   let l=Math.max(-k,1-d[j]);l+=mod(r[j]-l,W);
   for(let x=l;x<=k;x+=W){
    P[j+1]=P[j]+x;
    if(sp.every(([a,b,L,U])=>b!==j+1||(L<=P[b]-P[a]&&P[b]-P[a]<=U))&&rec(j+1))return true;
   }
   return false;
  }
  if(rec(0))return q;
 }
 return Infinity;
}
let seed=11235;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
for(let j=0;j<2048;j++){
 const n=2+R(4),W=[3,5,7][R(3)],d=Array.from({length:n},()=>1+R(20)),r=d.map(()=>R(W)),sp=[];
 for(let k=0;k<1+R(5);k++){
  let a=R(n),b=a+1+R(n-a),L=R(33)-16,U=L+R(15);
  sp.push([a,b,L,U]);
 }
 const a=R(W),t=first(d,r,W,sp,a), lim=t<Infinity?t+1:5, b=brute(d,r,W,sp,lim,a);
 if(t!==b)throw Error(JSON.stringify({d,r,W,sp,t,b}));
}
const s=[[0,2,12,Infinity],[1,3,-Infinity,-12]];
console.log(2048,[s.slice(0,1),s.slice(1),s].map(x=>first([15,15,15],[0,0,0],3,x)));
```
