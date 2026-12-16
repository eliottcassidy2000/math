# Order 62 Schläfli lifts: size 34 is excluded, size 33 reduces to two pages

The previous [arbitrary-depletion screen](https://github.com/eliottcassidy2000/math/blob/a7d6c835ffb6d0304d25c9e549d6f6bb6c7c43b5/research/erdos600-order62-arbitrary-depletion-heavy-fiber-screen.md) excluded fibers of size at least 35 from beating 648 edges. Here the case of largest fiber **34 has at most 635 edges**. If a largest fiber has size **33**, every putative improvement over 648 reduces to an isolated page of sizes **(13,16,33)** or **(14,15,33)**, with no other occupied fibers. This does not assert that either page beats 648. Cross-page lifts, other hosts and the original asymptotic Erdős problem are not covered.

## A distinguished page is cheaper than the pairwise tail bound

Use the 27-line incidence graph in its double-six coordinates (see replay). It has five triangles through each vertex, and each exterior vertex touches exactly one vertex of a base triangle. For a chosen head of size c, its ten neighbor fibers belong to five pairs; distinct pairs have no cross edges, since every base edge belongs to exactly one triangle. Its remaining sixteen nonneighbors induce a triangle-free graph, since a base triangle not containing the head must have exactly one vertex adjacent to it.

Let v be the total mass of these nonneighbors. An upper bound counts the exact/shared-budget local upper price for each head pair, then adds v·Σ_i max(a_i,b_i) and floor(v²/4). This is the nonnegative weighted triangle-free bound (compress nonadjacent masses to reach a clique). A five-slot knapsack over pair masses gives bounds **635,639,644** at c=34,33,32 respectively if every head pair has mass ≤26. The replay uses no cached table of small pages.

If instead a head pair has mass t≥27, mark the entire corresponding base triangle. Let r=62−c−t be the mass outside it. No support triangle meets the marked triangle in exactly two base vertices. Every edge from the marked page to the outside can therefore be charged to an outside base edge, with at most four such edge units per actual outside edge (at most two support triangles, two incident edges each). Give weight 5 to outside base edges whose third base vertex lies in the marked triangle, and weight one elsewhere. A weight-five edge belongs to no triangle on outside base vertices, since its third vertex is unique. Compressing nonadjacent masses in this weighted graph leaves a clique, hence gives the upper bound 5 floor(r²/4) on the whole extra cost. Unlike the earlier cross-term bound, a single outside vertex contributes exactly zero here.

## Common holes force reuse of actual board edges

In an isolated page, let x be the number of actual edges between the two smaller fibers of size a,b; H=ab−x holes are available. A head link of type (u,v,e) uses u and v endpoints, e actual base edges, and h=uv−e holes. Each used endpoint has degree 1 or 2 in the link, because the input graph has one or two triangles through each edge. Fix a reference head link (U,V,E) with maximal hole count J. For another link the reference rectangle and its rectangle share at least J+h−H holes. Each reference row absent from the other link loses at least V−2 common holes. Hence the number of absent reference rows is at most i=floor((H−h)/(V−2)), capped by U; if V≤2 use i=U. Similarly the absent-column ceiling is j. If u<U−i or v<V−j the type cannot coexist with the reference.

Removing i reference rows discards at most i+min(i,E−U) reference edges, since E−U rows have degree two. Similarly for the columns. Hence at least
`
           z = max(0,E − i − j − min(i,E−U) − min(j,E−V))
`
reference edges are reused by this other link. Across all other links the sum of these lower bounds is at most E: each reference edge was already used once and can be used at most once more. The shared triangle budget of those other links is 2x−E. For any quarter-integer λ≥0, price the candidate type by u+v−λz, take the old concave-hull bound in the triangle budget, then add λE plus reference incidence U+V and board edges x. This is a valid upper bound and can be minimized over a short fixed list of penalties. The exact replay evaluates scaled integer prices to avoid floating-point comparisons.

## Result of the finite screen

For c=34, pair masses below 27 have the bound 635. The larger masses are handled by the marked-page reduction plus the common-hole bound, again with ceiling 635. For c=33 and pair masses below 27 the bound is 639. Larger pairs leave exactly the two listed profiles undecided, both with r=0. In particular empty and singleton fibers anywhere in the 27-line host do not bypass these statements. Combined with the old c≥35 screen, any large-fiber competitor above 648 must have largest size at most 33.

```js

const pairs=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
function edge(i,j){if(i===j)return false;if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;if(i<12)return pairs[j-12].includes(i%6);return pairs[i-12].every(x=>!pairs[j-12].includes(x));}
let pages=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))pages.push([i,j,k]);
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j)&&pages.filter(p=>p.includes(i)&&p.includes(j)).length!==1)throw Error("unique page");
for(const p of pages)for(let i=0;i<27;i++)if(!p.includes(i)&&p.filter(v=>edge(i,v)).length!==1)throw Error("unique projection");
for(let i=0;i<27;i++)if(pages.filter(p=>p.includes(i)).length!==5)throw Error("five head pages");function local(a,b,c){
 let best=0;
 for(let x=1;x<=a*b;x++){
  const H=a*b-x, W=Array(2*a+1).fill(-1);W[0]=0;
  for(let u=1;u<=a;u++)for(let v=1;v<=b;v++){
   const w=Math.max(u,v,u*v-H);
   if(w<=2*Math.min(u,v))W[w]=Math.max(W[w],u+v);
  }
  const hull=[];
  for(let w=0;w<W.length;w++)if(W[w]>=0){
   const s=W[w];
   if(hull.length&&s<=hull.at(-1)[1])continue;
   while(hull.length>=2){
    const [a,b]=hull.at(-2),[c,d]=hull.at(-1);
    if((d-b)*(w-c)>(s-d)*(c-a))break;
    hull.pop();
   }
   hull.push([w,s]);
  }
  let u=c*hull.at(-1)[1];
  for(let j=1;j<hull.length;j++)if(c*hull[j][0]>=2*x){
   const [v,a]=hull[j-1],[w,b]=hull[j];
   u=c*a+Math.floor((2*x-c*v)*(b-a)/(w-v));break;
  }
  best=Math.max(best,x+u);
 }
 return best;
}

function upperHull(K,B,A){
 const S=[];for(let j=0;j<A.length;j++)if(A[j]>-1e8){if(S.length&&S.at(-1)[1]>=A[j])continue;
 while(S.length>=2){let [a,b]=S.at(-2),[c,d]=S.at(-1);if((d-b)*(j-c)>(A[j]-d)*(c-a))break;S.pop();}S.push([j,A[j]]);}
 for(let i=1;i<S.length;i++)if(K*S[i][0]>=B){let [a,b]=S[i-1],[c,d]=S[i];return K*b+Math.floor((B-K*a)*(d-b)/(c-a));}
 return K*S.at(-1)[1];
}
function anchored(a,b,c,limit){
 const L=2*a;
 for(let x=1;x<=a*b;x++){
  if(x+Math.min(4*x,c*(a+b))<=limit)continue;
  const H=a*b-x,T=[[0,0,0,0]],R=Array(L+1).fill(-1e9);R[0]=0;
  for(let u=1;u<=a;u++)for(let v=1;v<=b;v++)for(let e=Math.max(u,v,u*v-H);e<=Math.min(u*v,2*Math.min(u,v),2*x);e++){T.push([u,v,e,u*v-e]);R[e]=Math.max(R[e],u+v);}
  if(x+upperHull(c,2*x,R)<=limit)continue;
  for(const [U,V,E,J] of T){
   const mark=x+U+V;if(mark+Math.min((c-1)*(a+b),4*x-2*E)<=limit)continue;
   const C=[];for(const [u,v,e,h] of T){
    if(h>J||e>2*x-E)continue;
    const i=V>2?Math.min(U,Math.floor((H-h)/(V-2))):U,j=U>2?Math.min(V,Math.floor((H-h)/(U-2))):V;
    if(U-u>i||V-v>j)continue;
    const z=Math.max(0,E-i-j-Math.min(i,E-U)-Math.min(j,E-V));C.push([u+v,e,z]);
   }
   let possible=true;
   for(let t of [0,1,2,4,8,16,32,64]){
    const Q=Array(L+1).fill(-1e9);for(const [s,e,z] of C)Q[e]=Math.max(Q[e],4*s-t*z);
    if(mark+Math.floor((t*E+upperHull(c-1,2*x-E,Q))/4)<=limit){possible=false;break;}
   }
   if(possible)return [a,b,c,x,U,V,E,J,limit];
  }
 }return null;
}
function cap(c,tmax){
 const S=62-c;
 const G=Array.from({length:tmax+1},(_,t)=>Array.from({length:Math.floor(t/2)+1},(_,a)=>[t-a,local(a,t-a,c)]).filter(z=>z[0]<=c));
 let best=0;
 for(let v=0;v<=S;v++){
  const C=G.map(L=>Math.max(...L.map(([b,e])=>e+v*b)));
  let d=Array(S-v+1).fill(-Infinity);d[0]=0;
  for(let j=0;j<5;j++){let A=d.map(()=>-Infinity);for(let m=0;m<d.length;m++)for(let t=0;t<=Math.min(tmax,m);t++)A[m]=Math.max(A[m],d[m-t]+C[t]);d=A;}
  best=Math.max(best,d.at(-1)+Math.floor(v*v/4));
 }
 return best;
}
function check(c,t0,budget){
 if(cap(c,t0-1)>budget)throw Error("small groups");
 for(let t=t0;t<=62-c;t++){
  const r=62-c-t,lim=budget-5*Math.floor(r*r/4);
  for(let a=1;a<=t/2;a++){let b=t-a;
    if(local(a,b,c)<=lim)continue;
    const fail=anchored(a,b,c,lim);
    if(fail)remaining.push([a,b,c,r]);
  }
 }
}
const remaining=[];if(String([cap(34,26),cap(33,26),cap(32,26)])!=="635,639,644")throw Error("caps");
check(34,27,635);check(33,27,648);
if(JSON.stringify(remaining)!=="[[13,16,33,0],[14,15,33,0]]")throw Error(JSON.stringify(remaining));
console.log({remaining});

```

This is an exact upper screen for the page-local order-62 host of [Erdős #600](https://www.erdosproblems.com/600), not a resolution of that problem.
