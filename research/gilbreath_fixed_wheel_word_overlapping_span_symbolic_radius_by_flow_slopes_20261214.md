# Overlapping wheel spans have a magnitude-independent inverse on a fixed phase word

The [single-span symbolic Pareto inverse](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md) keeps allowed phase words implicit and the [disjoint-span inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) combines independent margins. For a **specified** phase word, arbitrary overlapping locks can instead be kept in one network. An inverse with a number of arithmetic operations independent of the numerical radius follows from bounding the integer slopes of its dual flows.

## The coupled network

Given r positive half-gaps d_i, perturb by integers δ_i with d_i+δ_i≥1 and |δ_i|≤k. Let Z_i=Σ_(j≤i)δ_j, fixing Z_0=0. Fix admissible word ρ_i=Z_i mod W; a particular wheel and its missed residues can be tested upfront on this word. Put Z_i=ρ_i+W x_i, with x_0=0 (choose ρ_0=0). Every span constraint on Z_v−Z_u, whether a fixed total or an exact interval, is two difference inequalities in x after rounding to the allowed rail; incompatible exact locks fail immediately. Overlap does not change the matrix. The physical driver box likewise gives an upper and a lower difference bound on x_i−x_(i−1).

At k=Wq+a for fixed residue a, divide the q-line into at most r+1 sectors at the lower saturation events k=d_i−1. In each sector, every inequality has the form `x_v−x_u ≤ A_e+B_e q` with integer A_e and B_e∈{0,1}. Span edges have B_e=0; the forward driver edge has slope 1 and the backward edge has slope 0 or 1. A single marked plus-group total becomes a threshold on c^T x after subtracting its residue offset and dividing by W. The vector c sums to zero, and its positive mass D=Σ_v max(c_v,0) is the number of contiguous plus runs. This is a one-margin result: arbitrarily many independent margin demands would require a different integrality proof.

## Domain cutoff and the slope-jump inverse

Domain feasibility is precisely nonnegativity of all directed cycle costs. This gives the exact first feasible integer q in the sector without searching radius size. Zero-slope negative cycles reject the sector. In the zero-slope subgraph compute all-pairs distances. Use slope-one arcs as vertices of an auxiliary graph: charge the intercept of one such arc plus the shortest zero-slope path from its head to the next arc's tail. Its minimum cycle mean μ gives the additional cutoff `q≥ceil(−μ)`; with no cycle it gives no cutoff. This follows by chopping an arbitrary original walk at its slope-one arcs. [Karp's algorithm](https://doi.org/10.1016/0012-365X(78)90011-0) can be used for the mean. Equivalently, the small replay computes minimum intercept for each length and slope among closed walks of length at most r+1; all offending simple cycles occur there.

On that domain, maximize c^T x. Difference constraint matrices are transposed node–arc incidence matrices, so the optimum at each integral q has an integral potential. With x_0 fixed this potential set is bounded by the bidirectional path bounds. Its dual is min-cost transshipment: send D units from the negative to the positive part of c using arc costs A_e+B_e q. An optimum integral dual flow exists and can be taken as D simple paths, because feasible q has no negative cycles and zero-cost cycles can be discarded. In particular its total slope is an integer from 0 to rD. Thus the optimum F(q) is an increasing concave lower envelope of affine lines on the feasible sector, with that bounded slope set.

Start at the first feasible integer q. If F(q) already reaches the desired normalized margin T, stop. Otherwise take the active flow line L(x)=F(q)+s(x−q) given by an optimum. If s=0 this sector cannot work. Else jump to q'=q+ceil((T−F(q))/s), or exit the sector if q' lies beyond it. This jump cannot skip a solution because F≤L. If q' is still insufficient, any active flow line there has **strictly smaller slope**: concavity precludes a larger slope, and a line with the same slope and lower intercept would already have beaten L at q. So at most rD+1 flow queries are needed in this sector. This works with widely disparate driver heights and even when the winning q has many digits. Depending on implementation, a dual transportation solver can use shortest-path distances between the supplies and demands followed by weighted assignment of the D units, using a lexicographic tie-break on slope.

For the actual first integer radius on this phase word, run the symbolic inverse at a=W−1, then refine only the winning block with at most ceil(log₂ W) ordinary monotone feasibility tests. The top-of-block check is exact because widening the radius cannot eliminate a feasible solution. A numerical modulus is used only arithmetically once the phase word is given. This **does not** search all phase words efficiently or supply prime realizations.

## Why the locks matter

In the replay every case contains the interleaved locks [0,2] and [1,3], as well as the total lock. There are 1,400 independent exact positive-composition comparisons, 332 feasible, with at most four pointwise flow queries for the tested sectors. In a four-driver case with each baseline 10^12, the least radius is 500,000,000,000; the winning top-phase block q=100,000,000,000 takes just **two** pointwise flow queries. The [coherence-versus-cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinction is literal: separate span optima do not compose, but their exact overlap equations are difference edges in one dual. Compare the [planar prefix dictionary](https://github.com/eliottcassidy2000/math/blob/4fb2f612a3bc1201cb44c0bcde6a27bfba934761/research/gilbreath_overlapping_adjacent_width_panels_planar_dual_decoder_20261214.md); its obstruction is parity frustration, whereas here a fixed wheel word removes parity choices and the remaining integer circulation has no planar restriction.

```js
function bounds(d,z,W,a,q,locks){
 const E=[];for(let i=1;i<=d.length;i++){
  const k=W*q+a,v=z[i]-z[i-1],lo=Math.ceil((Math.max(1-d[i-1],-k)-v)/W),hi=Math.floor((k-v)/W);
  const on=d[i-1]-1>k?1:0;
  E.push([i-1,i,hi-q,1],[i,i-1,-lo-on*q,on]);
 }
 for(const [l,r,t] of locks){
  const b=(t-z[r]+z[l])/W;if(!Number.isInteger(b))return null;
  E.push([l,r,b,0],[r,l,-b,0]);
 }
 return E;
}
function domain(E,n,lo){
 let q=lo;
 for(let root=0;root<n;root++){
  let A=Array.from({length:n},()=>Array(n+1).fill(Infinity));A[root][0]=0;
  for(let len=1;len<=n;len++){
   const B=Array.from({length:n},()=>Array(n+1).fill(Infinity));
   for(const [u,v,a,b] of E)for(let s=0;s<len;s++)B[v][s+b]=Math.min(B[v][s+b],A[u][s]+a);
   if(B[root][0]<0)return Infinity;
   for(let s=1;s<=len;s++)q=Math.max(q,Math.ceil(-B[root][s]/s));
   A=B;
  }
 }
 return q;
}
function oracle(E,n,q,c){
 const U=[],V=[];c.forEach((a,i)=>{if(a<0)for(let j=0;j<-a;j++)U.push(i);else for(let j=0;j<a;j++)V.push(i);});
 const good=(a,b)=>a[0]<b[0]||a[0]===b[0]&&a[1]<b[1],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]];
 const cost=U.map(u=>{
  let d=Array.from({length:n},()=>[Infinity,Infinity]);d[u]=[0,0];
  for(let j=1;j<n;j++){const a=d.slice();for(const [i,k,z,s] of E){const v=plus(d[i],[z+s*q,s]);if(good(v,a[k]))a[k]=v;}d=a;}
  return V.map(v=>d[v]);
 });
 const memo=new Map([[0,[0,0]]]);
 function transport(mask){
  if(memo.has(mask))return memo.get(mask);
  const m=mask.toString(2).replace(/0/g,"").length-1;
  let v=[Infinity,Infinity];for(let j=0;j<V.length;j++)if(mask>>j&1){
   const z=plus(transport(mask^(1<<j)),cost[m][j]);if(good(z,v))v=z;
  }
  memo.set(mask,v);return v;
 }
 return transport((1<<V.length)-1);
}
function solve(d,z,W,a,locks,ind,T){
 const n=d.length+1,c=Array(n).fill(0);let B=0;
 for(let i=0;i<ind.length;i++)if(ind[i]){c[i]--;c[i+1]++;B+=z[i+1]-z[i];}
 T=Math.ceil((T-B)/W);
 const S=[...new Set([0, ...d.map(k=>Math.max(0,Math.ceil((k-1-a)/W)))])].sort((a,b)=>a-b);S.push(Infinity);
 let probes=0;
 for(let j=0;j+1<S.length;j++){
  const E=bounds(d,z,W,a,S[j],locks);if(E===null)return [Infinity,probes];
  let q=domain(E,n,S[j]),last=Infinity;
  while(q<S[j+1]){
   const [f,s]=oracle(E,n,q,c);probes++;
   if(f>=T)return [q,probes];
   if(s>=last)throw Error("slope failed");
   last=s;if(!s)break;
   q+=Math.ceil((T-f)/s);
  }
 }
 return [Infinity,probes];
}
function brute(d,z,W,a,locks,ind,target){
 const total=d.reduce((u,v)=>u+v,0),x=[0];let best=Infinity;
 function go(i,remaining,margin,radius){
  if(i===d.length){if(remaining===0&&margin>=target)best=Math.min(best,Math.max(0,Math.ceil((radius-a)/W)));return;}
  for(let y=1;y<=remaining-(d.length-i-1);y++){
   const dt=y-d[i],v=x[i]+dt;
   if(((v-z[i+1])%W+W)%W)continue;
   if(locks.some(([l,r,t])=>r===i+1&&v-x[l]!==t))continue;
   x[i+1]=v;go(i+1,remaining-y,margin+(ind[i]?dt:0),Math.max(radius,Math.abs(dt)));
  }
 }
 go(0,total,0,0);return best;
}
let seed=4537;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n;}
let mx=0,feas=0,crossed=0;
for(let j=0;j<1400;j++){
 const r=4+rnd(3),d=Array.from({length:r},()=>1+rnd(6)),W=2+rnd(4),a=rnd(W);
 const z=[0,...Array.from({length:r-1},()=>rnd(W)),0],ind=Array.from({length:r},()=>rnd(2));
 const L=[[0,r,0],[0,2,z[2]+W*(rnd(3)-1)],[1,3,z[3]-z[1]+W*(rnd(3)-1)]];
 if(j%5===0)L.push([1,r,-z[1]+W*(rnd(3)-1)]);
 const T=rnd(12)-3,R=solve(d,z,W,a,L,ind,T),G=brute(d,z,W,a,L,ind,T);
 if(R[0]!==G)throw Error(JSON.stringify({d,z,W,a,L,ind,T,R,G}));
 mx=Math.max(mx,R[1]);if(G<Infinity)feas++;crossed++;
}
const large=solve([10**12,10**12,10**12,10**12],[0,0,0,0,0],5,4,[[0,4,0],[0,2,0],[1,3,0]],[1,0,1,0],10**12);
if(large[0]!==10**11)throw Error(JSON.stringify(large));
console.log({crossed,feas,mx,large});
```
