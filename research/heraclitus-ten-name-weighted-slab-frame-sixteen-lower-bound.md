# A weighted ten-name balanced frame needs at least sixteen pairs

This advances [Euler's fifteen-pair lower bound](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/euler-ten-name-weighted-slab-frame-fifteen-lower-bound.md) and keeps the [18-pair Paley upper bound](https://github.com/eliottcassidy2000/math/blob/2ecdf387475665ffb2d17f26b1c0014fbc0457b1/research/paley-conference-balanced-start-tight-frame-fourth-mode.md). The optimum for positive weights is now in **16–18**. The argument is finite but does not enumerate all subsets of the 126 possible slab pairs.

Suppose there are fifteen pairs. Rescale Euler's weights by vᵢ=(27/2)wᵢ, and use his simple graph of absolute inner product six. The necessary equations are
```
3vᵢ+Σ_(j∼i) vⱼ=3,    Σvᵢ=27/2,    0<vᵢ≤1 .
```
Write Δ=Σ(1−vᵢ)=3/2. Since the sum of the weights of any d neighbors is at least d−Δ, every degree is at most four. Also, on every graph edge uv the two row equations give vᵤ+vᵥ≤3/2. Every disjoint edge therefore uses at least 1/2 of Δ, so the matching number is at most three.

**Three matching edges.** They spend all the deficit. Equality in each endpoint inequality implies there are no other incident edges, and all remaining vertices have v=1, so are isolated. The six matched vertices have w=3/54 and all others w=4/54. For any two original coordinate names, tight covariance gives total separated weight 30/54. Thus the number of matched-vertex cuts separating them is 2 mod 4, hence either 2 or 6. View the ten names as binary columns across those six cuts. If one pair of columns is antipodal (distance 6), distances from any third column to them sum to 6, impossible with both distances in {2,6}. Hence every coordinate pair would have distance two. But six balanced cuts each separate 25 pairs, so the total distance is 150 rather than 90. Contradiction.

**At most one matching edge.** If there are edges, every two of them intersect. The only possibilities apart from isolated vertices are a star or a triangle. A k-leaf star has central weight 3(3−k)/(9−k) by its equations, so positivity allows only k=1,2. Their deficits are 1/2 and 6/7, respectively. A triangle has deficit 6/5. None gives 3/2; the edgeless case also fails.

**Exactly two matching edges.** Name their four endpoints 0,1,2,3 with edges 01 and 23. Their complement is independent by maximality, so each of its non-isolated vertices is described by a nonempty neighbor subset A of the four endpoints. Count its multiplicity k_A and write x_i=v_i on the endpoints. Each outside occurrence has weight 1−(Σ_(i∈A)x_i)/3. Check only the 16 possibilities for the remaining edges between the four endpoints, and the bounded multiplicities subject to degree at most four and absence of a third matching edge. Substitution in the four original equations and the deficit equation yields the five rows
```
18x_i + 6 Σ_(j∼i within the four)x_j
       −2 Σ_(A∋i) k_A Σ_(j∈A)x_j = 18−6 Σ_(A∋i)k_A
Σ_i 2(3−Σ_(A∋i)k_A)x_i=15 .
```
The exact replay below checks 653 cases of these small systems. None has positive weights; no rank-deficient consistent case is skipped. A labeled graph may occur several times through the choice of matching; this is irrelevant for exclusion. Nonisolated outside types are counted only by multiplicity, and the number of isolates is determined by the total of fifteen vertices.

```js
function audit(){

const masks=Array.from({length:15},(_,i)=>i+1),pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let cand=0, valid=0, unresolved=[], found={};
function match3(E){
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(!(E[i]&E[j]))for(let k=j+1;k<E.length;k++)if(!((E[i]|E[j])&E[k]))return true;
  return false;
}
function solve(H,sets,degA){
  const h=H.map((t,i)=>[...t.map((p,j)=>i===j?18:6*p),18-6*degA[i]]);
  for(const [A,k] of sets) if(k)for(let i=0;i<4;i++)if(A>>i&1)for(let j=0;j<4;j++)if(A>>j&1)h[i][j]-=2*k;
  h.push([...degA.map(d=>2*(3-d)),15]);
  const A=h.map(l=>l.map(BigInt));let t=0;
  const ab=n=>n<0n?-n:n;
  const gcd=(a,b)=>{a=ab(a);b=ab(b);while(b)[a,b]=[b,a%b];return a||1n};
  for(let j=0;j<4;j++){
    const i=A.findIndex((r,i)=>i>=t&&r[j]);if(i<0)continue;
    [A[i],A[t]]=[A[t],A[i]];
    for(let k=0;k<5;k++)if(k!==t&&A[k][j]){
      const a=A[t][j],b=A[k][j],l=A[k].map((x,v)=>a*x-b*A[t][v]);const g=l.reduce(gcd,0n);A[k]=l.map(x=>x/g);
    }t++;
  }
  if(A.some(l=>!l.slice(0,4).some(Boolean)&&l[4]))return;
  if(t<4){unresolved.push([H,sets,A.map(l=>l.map(String))]);return}
  const f=A.slice(0,4).map((l,i)=>{const g=gcd(l[4],l[i]),sg=l[i]>0n?1n:-1n;return [l[4]*sg/g,l[i]*sg/g]});
  if(f.some(([n,d])=>n<=0n||n>d))return;
  const offs=[];
  for(const [a,k] of sets)if(k){let n=3n,d=1n;for(let i=0;i<4;i++)if(a>>i&1){n=n*f[i][1]-d*f[i][0];d*=f[i][1];}d*=3n;const g=gcd(n,d);if(n<=0n||n>d) return;for(let i=0;i<k;i++)offs.push([n/g,d/g]);}
  const W=[...f,...offs,...Array.from({length:11-offs.length},()=>[1n,1n])].map(a=>a.join('/')).sort().join(',');
  found[W]=(found[W]??0)+1;valid++;
}
for(let bm=0;bm<64;bm++)if((bm&33)===33){
 const H=Array.from({length:4},()=>Array(4).fill(0)); const E=[];
 for(let i=0;i<6;i++)if(bm>>i&1){const [a,b]=pairs[i];H[a][b]=H[b][a]=1;E.push((1<<a)|(1<<b));}
 const cap=H.map(t=>4-t.reduce((a,b)=>a+b,0));const deg=[0,0,0,0],sets=[];
 function rec(i,used){
  if(i===15){cand++;solve(H,sets,deg);return}
  const mask=masks[i],u=[0,1,2,3].filter(j=>mask>>j&1); 
  const k=Math.min(11-used,...u.map(j=>cap[j]-deg[j]));
  const start=E.length;
  for(let q=0;q<=k;q++){
    if(q){for(const j of u){E.push((1<<j)|(1<<(3+used+q)));deg[j]++}}
    if(match3(E)){for(const j of u)deg[j]-=q;E.length=start;return}
    if(q)sets.push([mask,q]);rec(i+1,used+q);if(q)sets.pop();
  }
  for(const j of u)deg[j]-=k;E.length=start;
 }rec(0,0);
}
return [cand,valid,unresolved,found];
}
const [tested,ok,uncertain]=audit();
if(tested!==653||ok!==0||uncertain.length)throw Error("weighted frame audit failed");
```
