# Any strictly convex paid hexagon supports the two omitted-label Petersen repairs

The two named exceptional triple repairs of Petersen can share a straight drawing with exactly three crossings while **keeping an arbitrary prescribed strictly convex hexagonal rim fixed**. If its six vertices are rational and its six sides have rational lengths, every edge of the completed drawing has rational length, with rational coordinates for all four new vertices. The three long diagonals of the rim need not have rational lengths. If the three long diagonals concur, **both** of the two labelled crossing schemes can be realized on that very same rim. One final dilation makes each completed drawing integral, and a common dilation works for the two completions if one wants identical integer pins. This strengthens the [one-fixture existence and 20-scheme census](https://github.com/eliottcassidy2000/math/blob/5b5459f7b08fefbce87429c7276e5f8690ed03ea/research/petersen-common-integral-frames-for-omitted-label-triples.md). It is a finite pinned-rim result, not an audit of the general [integral drawing preprint](https://hexagonmath.org/pdf/2612.03660v1).

## Nonconcurrent diagonals

Keep the same labels as in the archived six-cycle reduction. Its cyclic order is (02,13,04,12,03,14). Each long diagonal represents one two-edge path, with leaf 34,24,23 respectively, and the other three edges form a star from 01 to these leaves. Orient the paths from the first three rim vertices to their opposites. The first arms have colors T₁,T₀,T₁ (the two sets of three deleted edges); each second arm has the opposite color.

The long diagonals cross pairwise. If they do not concur, their three crossing points form an interior triangle. Put each leaf in the relative interior of that triangle's side along its diagonal and put the star center in the triangle's interior. The star adds no crossings, and each pair of paths crosses exactly once.

To see that each of those crossings is between different colors, let v_i be the three oriented diagonal vectors, i=0,1,2. Convex cyclic order makes cross(v₀,v₁), cross(v₀,v₂), cross(v₁,v₂) nonzero with the same sign. For the pairwise intersections P_ij, put

    P_02−P_01=t₀v₀,   P_12−P_01=t₁v₁,   P_12−P_02=t₂v₂.

Then t₁v₁=t₀v₀+t₂v₂; determinant comparison gives all three t_i the same sign. Thus the other diagonal labels are encountered in increasing order on all three paths, or decreasing on all three. In the increasing case the (0,1) crossing is before both leaves, (0,2) is after the first and before the second, and (1,2) is after both. Each pair is opposite-colored; reversing all orders flips both colors at each crossing and keeps this property. Removing either color leaves a plane drawing.

## Concurrent diagonals: a small local triangle without moving the rim

Let P be the concurrence point. Choose three parallel translates of the oriented lines by displacements εw_i so that they form a small nondegenerate intersection triangle. Put each leaf inside its side and put the star center inside the triangle, as above, but draw the six arms to the **original** rim pins. After rescaling by 1/ε about P, each fixed endpoint recedes along the appropriate original direction; on bounded neighborhoods the arms converge to their respective halves of the translated lines. Their three transverse pairwise crossings and the strict orders relative to the leaves therefore persist for sufficiently small ε. There are no other new crossings: each pair has only one limiting meeting near P, the endpoints are separated on the rim, and all three star segments remain inside the central triangle up to an arbitrarily small relative perturbation. More explicitly, the star segments converge to interior triangle segments meeting their own sides transversely at an endpoint, and a sufficiently small perturbation cannot acquire intersections with the other sides. The boundary stays convex and fixed. Reflecting the translated line offsets through P reverses the sign of every t_i, so it realizes the other scheme on the same pins.

## Pay the four new vertices with exactly three fixed distances per leaf

Use the [three-point density theorem of Corvaja–Turchet–Zannier](https://link.springer.com/article/10.1007/s10711-025-01019-0): for three noncollinear rational centers, if their rational quadratic distance form represents a square, points at rational distance to all three are dense. In the applications here it represents a square simply because **one** pair of centers already has rational distance. Rational distances also force the new coordinates rational, by subtracting the squared-distance equations at the three noncollinear rational centers.

First place the new star center in a sufficiently small neighborhood of its provisional position at rational distance from the **first three consecutive rim vertices**. Their first two form a paid side, so the density theorem applies. Now place the three leaves independently, using each pair of opposite rim vertices and the new center as the three prescribed neighbors. Each such neighbor triple is noncollinear and has a paid side from the center to its first rim vertex, by the first step. Thus there are rational choices in the required leaf neighborhoods without assuming that any long rim diagonal is paid. The crossing pattern is open under these perturbations. The arithmetic order matters: placing a leaf before its center would not guarantee a paid side among its eventual three prescribed neighbors.

## Replay of the two geometric patterns on one concurrent rim

This only checks topology with integer coordinates. The preceding theorem is what pays all lengths. The provisional vertices are on an exact common rim in both runs; integer determinant predicates certify the resulting three crossings.

~~~js
const names=["02","13","04","12","03","14","34","24","23","01"];
const E=names.flatMap((a,i)=>names.slice(i+1).filter(b=>[...a].every(v=>!b.includes(v))).map(b=>[a,b]));
const det=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
function crossings(P){
 const V=Object.fromEntries(names.map((n,i)=>[n,P[i]])),out=[];
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
  const [a,b]=E[i], [c,d]=E[j];
  const [A,B,C,D]=[a,b,c,d].map(x=>V[x]);
  if(det(A,B,C)*det(A,B,D)<0&&det(C,D,A)*det(C,D,B)<0)out.push([a+"-"+b,c+"-"+d].sort().join(" × "));
 }
 return out.sort();
}
function fixture(rim,epsilon){
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),s=(a,t)=>a.map(x=>x*t),cross=(a,b)=>a[0]*b[1]-a[1]*b[0];
 const A=rim.slice(0,3), B=rim.slice(3),v=A.map((a,i)=>sub(B[i],a));
 const shift=[[1,0],[0,1],[0,0]];
 const a=A.map((x,i)=>add(x,s(shift[i],epsilon)));
 const p=(i,j)=>add(a[i],s(v[i],cross(sub(a[j],a[i]),v[j])/cross(v[i],v[j])));
 const X=p(0,1),Y=p(0,2),Z=p(1,2);
 return [...rim,s(add(X,Y),.5),s(add(X,Z),.5),s(add(Y,Z),.5),s(add(add(X,Y),Z),1/3)].map(x=>x.map(y=>Math.round(y*16384)));
}
const input=[[4,0],[2,4],[-2,3],[-4,0],[-2,-4],[2,-3]];
const positive=fixture(input,1/64),negative=fixture(input,-1/64);
const C=[crossings(positive),crossings(negative)];
if(C.some(x=>x.length!==3)||String(C[0])===String(C[1]))throw C;
console.log(positive,negative,C);
~~~
