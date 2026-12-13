# A prism repair on any cyclic one-page rail

[Euler's three-tip prism](https://github.com/eliottcassidy2000/each-problem/commit/3aa65f029711bcd1b279aacd72df2d0b020ddb1a) beats the [six-endpoint conflict obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/8f67dd8bece7f002e9d069509260218f5bb05a0e). This note generalizes that move to two copies of any one-page graph, retains cyclic orientations, and replaces the zero-exterior-witness condition by an exact matching budget. Compare the [Petersen doily's no-addition obstruction](ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md) and the [frozen-arrow reconfiguration test](https://github.com/eliottcassidy2000/math/commit/280403199496aa66b4fd457e09a5a56607f92b0b): orientation is an extra mark, not a consequence of the edge budget. This is a class of prism hosts for [Erdős #600](https://www.erdosproblems.com/600), not an existence theorem for favorable configurations in extremizers.

## 1. Two extra spokes per active rung, still cyclic

Let H be any graph in which each edge lies in exactly one triangle. Make two copies a_v,b_v of its vertices, and for each v add a rung triangle a_v b_v c_v, with distinct c_v. There are no other edges. Every old edge has one page: the horizontal triangles are the copies of H's triangles, and all mixed triangles are rungs. Let n_+ be the number of nonisolated vertices of H.

Orient every triangle of H cyclically; since its edges partition into triangles, this gives an oriented graph D and each nonisolated vertex has equally many incoming and outgoing edges. Orient both horizontal copies the same way, and each rung a_v→b_v→c_v→a_v. Independently for each active v choose an outgoing neighbor o(v) and an incoming neighbor i(v). They are distinct. Insert
```
a_(o(v)) → c_v → b_(i(v)).
```
That means two new oriented edges, not a replacement. The chosen top page is c_v→a_v→a_(o(v))→c_v. The chosen bottom page is b_(i(v))→b_v→c_v→b_(i(v)). These are cyclic.

There is no other new triangle in the isolated host. Two spokes at one tip lead to different indices on opposite rails, with no edge between them. Two spokes at different tips can share a rail endpoint but the tips are independent. The only old internal witness of a new spoke is its original endpoint on its rail. Thus each top horizontal edge can be charged only by the tip at its tail in D, and each bottom horizontal edge only by the tip at its head. Old tip edges are each charged once, and vertical edges remain at one page. Each new edge has exactly one page. The net gain is **2 n_+**, with every triangle cyclic and every old orientation retained.

In the restricted family of spokes from c_v to a_w or b_w with vw∈E(H), this gain is optimal: each spoke through the top (respectively bottom) rail spends the unique spare page of c_v a_v (respectively c_v b_v). There can be at most one of each. Fixing D alone gives at least ∏_(v active) (d_H(v)/2)^2 distinct optimal oriented banks. The prism is the case H=C3, where the orientation fixes one incoming and one outgoing choice at each tip. No 2-factor, regularity, or triangle packing between distinct rungs is assumed.

## 2. The exact exterior-witness relaxation

Embed the *induced* two-rail/rung patch in a general cap-one host and take the same proposed spoke bank. All its internal old edges already have a page inside the patch. For each proposed spoke e, record its set W_e of old common neighbors outside the patch. A selected subbank works at cap two **if and only if**:

1. each selected e has at most one exterior witness;
2. for each exterior vertex x, the selected spokes with x∈W_e form a matching on patch vertices.

Indeed every new triangle contains one new edge even in the ambient host (two inserted edges would have to share a patch vertex and then only see patch endpoints). The new edge gets its one internal page and |W_e| extra pages. The internal old page use was already disjoint. Every old exterior edge gained by an insertion is x–v with x outside and v a patch endpoint; it gains exactly the number of selected spokes at v witnessed by x. This proves the criterion both ways, including that no old page disappears.

In particular discard spokes with more than one exterior witness. All zero-exterior spokes are free. For each x, put the eligible spokes having sole exterior witness x in a bipartite graph B_x between tips and rail endpoints. The exact best size **within this bank** is
```
# zero-exterior spokes + sum_x maximum matching size of B_x.
```
This strictly relaxes requiring zero exterior witnesses everywhere. If all |W_e|≤1 and every B_x has maximum degree ≤D, the bipartite matching bound keeps at least 2 n_+/D spokes for D≥1 (or all if no external edges are used). In the original triangular prism each B_x has degree at most two, so this retains at least three insertions even if there is one exterior witness per proposal. If an existing cyclic orientation of the entire host must be retained as well, first discard an eligible spoke unless its fixed internal orientation and the old two-edge path through its sole exterior witness close cyclically. The same matching formula then applies.

The exterior witness is a *resource indexed by a real old edge*, not merely a number attached to the new chord. The missing global step is to force many banks of this kind, or a substitute, in an extremizer. In particular the doubled-rail construction itself is not asserted extremal.

## Exact replay

On all triangular edge packs on six labels that give one page per edge, verify the gain and the cyclic orientations. Independently test all subbanks of the prism spokes with one outside vertex attached to an independent marked set, completing each of its old incident edges by a private page. This gives 2,937 checks of the construction and the exact exterior test.

```js
const key=(a,b)=>a<b?a+":"+b:b+":"+a;
const adj=E=>(a,b)=>E.has(key(a,b));
const put=(E,a,b)=>E.add(key(a,b));
const pages=(E,N,a,b)=>{const A=adj(E);let w=0;for(let i=0;i<N;i++)w+=+(A(a,i)&&A(b,i));return w;};
const valid=(E,N,cap)=>[...E].every(v=>{let [a,b]=v.split(":").map(Number),w=pages(E,N,a,b);return w>=1&&w<=cap;});
function board(n,tris){
 const E=new Set(), arrows=new Set(), At=(a,b)=>a+":"+b, A=(a,b)=>{put(E,a,b);arrows.add(At(a,b));};
 const S=[],I=Array(n).fill(-1),O=Array(n).fill(-1);
 for(const T of tris)for(let j=0;j<3;j++){let u=T[j],v=T[(j+1)%3];A(u,v);A(n+u,n+v);O[u]=v;I[v]=u;}
 for(let u=0;u<n;u++){
  A(u,n+u);A(n+u,2*n+u);A(2*n+u,u);
  if(O[u]>=0){S.push([2*n+u,O[u],O[u],2*n+u],[2*n+u,n+I[u],2*n+u,n+I[u]]);}
 }
 return {E,S,arrows};
}
function cyclic(N,E,A){for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(E.has(key(a,b)))for(let c=b+1;c<N;c++)if(E.has(key(a,c))&&E.has(key(b,c))){
 if(!((A.has(a+":"+b)&&A.has(b+":"+c)&&A.has(c+":"+a))||(A.has(b+":"+a)&&A.has(c+":"+b)&&A.has(a+":"+c))))return false;
 }return true;}
let checks=0;
function all(n){
 let T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push([i,j,k]);
 for(let mask=0;mask<1<<T.length;mask++){
  let F=T.filter((_,i)=>(mask>>i)&1),K=new Set();for(let t of F)for(let i=0;i<3;i++)put(K,t[i],t[(i+1)%3]);
  if(K.size!==3*F.length||!valid(K,n,1))continue;
  let {E,S,arrows:A}=board(n,F);
  if(!valid(E,3*n,1))throw Error("old");
  for(let [u,v,s,t] of S){put(E,u,v);A.add(s+":"+t);}
  if(!valid(E,3*n,2)||!cyclic(3*n,E,A))throw Error("cyclic patch");checks++;
 }
}
all(6);
const {E:base,S}=board(3,[[0,1,2]]);
for(let mask=0;mask<512;mask++){
 let K=Array.from({length:9},(_,i)=>i).filter(j=>(mask>>j)&1),A=adj(base);
 if(K.some(u=>K.some(v=>A(u,v))))continue;
 let E=new Set(base),N=10;
 for(let u of K){put(E,u,9);put(E,u,N);put(E,9,N);N++;}
 if(!valid(E,N,1))throw Error("external input");
 for(let b=0;b<64;b++){
  let F=new Set(E),seen=new Set(),ok=true;
  S.forEach(([u,v],j)=>{if(!(b>>j&1))return;
   put(F,u,v);if(K.includes(u)&&K.includes(v)){
    if(seen.has(u)||seen.has(v))ok=false;seen.add(u);seen.add(v);
   }});
  if(ok!==valid(F,N,2))throw Error("external criterion");checks++;
 }
}
console.log({checks});
```
