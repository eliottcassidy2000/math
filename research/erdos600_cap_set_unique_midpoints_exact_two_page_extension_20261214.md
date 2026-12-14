# Unique midpoints give the exact one-bank extension of a cap-set page graph

The [cap-set progression graph](https://github.com/eliottcassidy2000/math/blob/7e7dfc4003983823c5a5d52b2d50be6bf4a66f31/research/ramanujan_ternary_grassmann_probes_cap_sets_progression_hosts.md) is naturally cap one. In the symmetric version it cannot use exactly two pages at all: the two other shifts can be interchanged. Breaking symmetry in just one bank gives a precise extension problem: **maximum matching in the graph of unique midpoints**. This gives a 28-direction cap-two page template on a 27-point ternary fiber, beating the 27-direction quadratic cap-one template on the same carrier. It does not beat every other cap-two graph on that order.

## Symmetric palettes give odd pages

For V=F₃^d use three copies A,B,C of V. Orient each pair cyclically A→B→C→A; keep an edge whose difference belongs to the corresponding shift bank D₁,D₂,D₃. A triangle is exactly a triple of allowed directions summing to zero, based at any address in A. Thus every edge with direction u in one bank has as many pages as there are ordered complementary directions in the other two banks summing to −u.

With all three banks S, where u belongs to S, swapping the other directions is an involution; its sole fixed ordered pair is (u,u). The codegree is therefore odd. If S is a cap set it is one; introducing a progression raises some codegree to at least three, not two. This obstruction survives arbitrary tensor products of symmetric palettes.

## The exact asymmetric enlargement

Keep the last two banks S,S for a cap set S, and let the first be S∪W with W disjoint from S. Write Γ(S) for the simple graph on S joining distinct x,y when their midpoint −x−y has exactly one representation as an **unordered distinct pair** from S. This midpoint is never in S, by the cap condition.

Every new direction u must have one or two pages. Its ordered representations with the last two directions come in pairs, so it must have precisely one unordered representation: it corresponds to an edge of Γ(S). Each old direction x in either unchanged bank has its diagonal page plus one for every selected pair incident with x. Consequently the new directions are legal exactly when the pairs form a matching. Conversely a matching guarantees codegree one or two on every edge, including all the new ones. The maximum total number of directions for this **fixed-bank** problem is therefore 3|S|+ν(Γ(S)). This argument also tracks the page inventory: for a matching of m pairs, there are 3|S|−4m one-page directions and 5m two-page directions.

## A sharp small instance and a tensor transfer

Use the nine-point cap T={(x,y,x²+y²): x,y∈F₃} in V=F₃³. For an off-cap midpoint with horizontal coordinate v, the two endpoints are indexed by v±w and its height is Q(v)+Q(w). Each nonzero value of the anisotropic Q occurs at four w, so every off-cap midpoint has two distinct unordered representations. Hence Γ(T) is empty: the full nine-point bank cannot be enlarged in one slot at all.

Delete one point. Using base-three addresses x+3y+9z, the eight-point bank S and an exclusive midpoint matching are:
```
S = 0, 12, 15, 10, 22, 25, 11, 23
pairs (10,22), (15,11), (25,23), (0,12)
midpoints 7, 13, 18, 24
```
There are now 12,8,8 directions. The score 28 is optimal among **subbanks of T** using this one-slot operation: nine points have score 27, eight have at most 28 by matching, and at most seven gives at most 24. The graph has 756 edges on 81 vertices (216 one-page and 540 two-page). The [polar graph](https://github.com/eliottcassidy2000/math/blob/7e7dfc4003983823c5a5d52b2d50be6bf4a66f31/research/ramanujan_ternary_grassmann_probes_cap_sets_progression_hosts.md) is a different carrier; its denser count is not contradicted.

For two cap sets, Γ(S×T) is the Cartesian product Γ(S)□Γ(T). The count of ordered midpoint representations multiplies across coordinates. Distinct endpoints in both coordinates give at least four, and equality in one coordinate gives exactly one representation there because that factor is a cap set. This characterizes the edges. In particular Γ(S×T^k) is a disjoint union of 9^k copies of Γ(S), so the 28/27 boost over the symmetric quadratic template survives any number of ordinary nine-point factors. Gluing over unique old pages also gives F₂(27n)≥252 F₁(n) and the symmetric comparator F₁(27n)≥243 F₁(n), both as construction bounds, not a ratio of extremal functions.

The replay checks all nonempty subbanks of the nine-point cap and verifies every direction count of the displayed maximizer. The unrestricted same-order Erdős #600 gap remains open.

```javascript
function test(){
 const v=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)], enc=a=>a[0]+3*a[1]+9*a[2],add=(u,w)=>enc(v(u).map((x,i)=>(x+v(w)[i])%3)),neg=x=>enc(v(x).map(y=>(3-y)%3));
 const S=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++)S.push(enc([x,y,(x*x+y*y)%3]));
 const mid=(a,b)=>neg(add(a,b));
 function best(T){
  const C=Array.from({length:27},()=>[]);
  for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)C[mid(T[i],T[j])].push([i,j]);
  const E=C.flatMap((x,i)=>x.length===1?[[...x[0],i]]:[]);let w=[];
  function dfs(i,M,A){if(i===E.length){if(A.length>w.length)w=A;return;}
    dfs(i+1,M,A);const [a,b]=E[i];if(!(M>>a&1)&&!(M>>b&1))dfs(i+1,M|1<<a|1<<b,[...A,E[i]]);
  }
  dfs(0,0,[]);return w.map(([i,j,k])=>[T[i],T[j],k]);
 }
 let vals=new Map(),w=null,score=0;
 for(let m=1;m<512;m++){
  const T=S.filter((_,i)=>m>>i&1),M=best(T),h=3*T.length+M.length;
  vals.set(T.length,Math.max(vals.get(T.length)||0,h));
  if(h>score){score=h;w={T,M};}
 }
 const L=w.T.concat(w.M.map(s=>s[2])), hist=[0,0,0];
 for(let a=0;a<3;a++)for(const x of [L,w.T,w.T][a]){
  const Y=[L,w.T,w.T][(a+1)%3],Z=new Set([L,w.T,w.T][(a+2)%3]);
  const d=Y.filter(y=>Z.has(neg(add(x,y)))).length;
  if(d<1||d>2)throw Error("codegree");hist[d]++;
 }
 return {score,w,vals:[...vals.entries()].sort((x,y)=>x[0]-y[0]),hist};
}
console.log(test());
```
