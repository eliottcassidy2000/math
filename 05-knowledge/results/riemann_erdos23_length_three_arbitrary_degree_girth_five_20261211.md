# Length-three subdivisions: the sharp pentagon bound at arbitrary core degree

This closes the length-three case left after [the finite pentagon subdivision bound](kaczynski_erdos23_girth_five_finite_subdivision_bound_20261211.md) for larger lengths and the subcubic argument. Let G be any simple graph of girth at least five. Replace each edge by a private path of length three. Give all physical vertices arbitrary nonnegative masses, summing to W, and give each physical edge the product of its endpoint masses. Then the weighted bipartization bill is at most W²/225, with **no maximum-degree assumption**. If the core contains a pentagon, the physical odd girth is 15 and the bound is sharp. Cores with squares are not handled.

For each core edge e let x_e be the square root of the cheapest physical product on its path. Fixing colors on the core hubs, a length-three path costs zero when the hubs differ and x_e² otherwise; in the latter case place the one bad edge at a cheapest position. Each path's two private masses cost at least 2x_e. If assigned one distinct hub, the three masses cost at least √8 x_e: the private vertex adjacent to that hub has mass v, and the other two masses are at least x_e²/v each. The zero-load case is immediate. Assigning paths to children in a rooted forest permits these extra charges without any degree bound.

## No positive forced closure

Take the five heaviest core edges, not four. With fewer than five positive loads the bill is zero. These five either contain a pentagon or form a forest. If they form a forest, force their endpoints bichromatic and flip the components independently. Suppose no positive edge is then forced monochromatic. With t the sixth load and R the sum of loads outside the forced forest, the expected bill is at most tR/2. Assign all five forced paths distinct child hubs. Then W≥5√8 t+2R and W²≥40√8 tR, so the bill is at most W²/(80√8)≤W²/225.

## Positive forced closure

If the five forced edges form a pentagon, set its weakest edge aside. If they form a forest but force a nonzero outside edge monochromatic, the path between its ends has even length and, by girth and the number of forced edges, length four. Together with the outside edge it forms a pentagon. In both cases let r>0 be the load of the edge set aside, and s the fifth-heaviest load globally. Then r≤s and the four other pentagon loads are at least s. Color the pentagon paying only r².

Let U be the sum of outside loads, and t,z the largest and second-largest outside loads, with missing loads zero. Importantly z≤s even if t>s, since at least four of the global top five lie on the pentagon. Contracting the entire pentagon to one vertex creates no parallel edges: an outside vertex cannot touch two pentagon vertices, since a second contact would make a triangle or square. There are also no pentagon chords. Thus forcing the t-edge leaves every other outside edge either randomly paid with probability one-half or identical to a forced edge (the latter is impossible in this simple contracted graph). The expected bill is at most r²+z(U−t)/2≤r²+z(U−z)/2.

At the same time, the two heaviest outside paths form a forest after contraction. Root its component containing the pentagon there, and every other component anywhere. Charge the t- and z-paths to distinct child hubs outside the pentagon. Charge the pentagon in full: summing endpoint AM–GM over its physical cycle gives mass at least 3(4s+r). All these charges are disjoint. Therefore
```
W ≥ 3(4s+r)+2U+(√8−2)(t+z)
  ≥ 3(4s+r)+2U+(3/2)z .
```

It remains to compare these bounds. Scale by r and put A=s/r≥1, u=U/r and w=z/r∈[0,A], with u≥w. We need
```
F(u,w) = (4A+1+(2/3)u+w/2)^2/25 − 1 − w(u−w)/2 ≥ 0.
```
For fixed w this is a convex quadratic in u. If the constrained minimum is at u=w then it is nonnegative since 4A+1≥5. Otherwise w exceeds w_0=24(4A+1)/197, and the unrestricted minimum is the concave quadratic
`(3A+3/4)w − (169/64)w² − 1`.
At w=w_0 it coincides with the already nonnegative boundary value. At w=A it is (23/64)A²+(3/4)A−1≥7/64. Concavity then proves the comparison. This completes the weighted bound. To attain it put equal masses on the physical pentagon and zero elsewhere.

The extra ingredient is two distinct outside hub charges, even though only the largest outside edge is forced bichromatic. The second load bounds all residual prices. The proof also works if the odd path lengths vary but are at least three and the physical odd girth is 15: take the same three-vertex charge at an assigned end, pair any remaining private vertices, and use the actual cycle for its mass charge.

## Exact replay

Enumerates all core hub colorings in 192 mass instances (Petersen and two nonsubcubic cores), testing the randomized bound under the three forced-closure branches.

```js
console.log((function(){
const P=[];
for(let i=0;i<5;i++)P.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
const Q=[[0,1],[1,2],[2,3],[3,4],[4,0],[0,5],[5,6],[6,7],[7,8],[8,0],[0,9],[9,10],[10,11],[11,12],[12,0]];
const R=[[0,1],[1,2],[2,3],[3,4],[4,0],[0,5],[5,6],[6,7],[7,8],[8,9],[9,0],[2,10],[10,11],[11,12],[12,2],[6,10]];
let seed=48129;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
let tested=0,branches=[0,0,0];
for(const E of [P,Q,R]){
 const n=1+Math.max(...E.flat());
 for(let k=0;k<64;k++){
  const H=Array.from({length:n},()=>rand()%40),A=E.map(()=>rand()%40),B=E.map(()=>rand()%40);
  const W=[...H,...A,...B].reduce((a,b)=>a+b,0);
  const weights=E.map(([u,v],j)=>Math.min(H[u]*A[j],A[j]*B[j],B[j]*H[v]));
  const J=E.map((_,j)=>j).sort((a,b)=>weights[b]-weights[a]||a-b),T=J.slice(0,5);
  const bad=(z,j)=>!(((z>>E[j][0])^(z>>E[j][1]))&1);
  const colors=Array.from({length:2**(n-1)},(_,j)=>j);
  const good=colors.filter(z=>T.every(j=>!bad(z,j)));
  let chosen,base=[];
  if(good.length&&J.slice(5).every(j=>!weights[j]||good.some(z=>!bad(z,j)))){chosen=good;branches[0]++;}
  else{
   let close;
   if(!good.length){base=T;close=T[4];branches[1]++;}
   else{
    close=J.slice(5).find(j=>weights[j]&&good.every(z=>bad(z,j)));branches[2]++;
    const path=T.filter(j=>{const rem=T.filter(i=>i!==j);return colors.some(z=>!bad(z,close)&&rem.every(i=>!bad(z,i)));});
    base=[...path,close];
   }
   if(base.length!==5)throw Error("bad cycle");
   const top=J.find(j=>!base.includes(j));
   chosen=colors.filter(z=>base.every(j=>bad(z,j)===(j===close))&&(top===undefined||!bad(z,top)));
  }
  if(!chosen.length)throw Error("empty colors");
  let tot=0;for(const z of chosen)for(let j=0;j<E.length;j++)if(bad(z,j))tot+=weights[j];
  if(225*tot>W*W*chosen.length)throw Error(JSON.stringify({k,tot,W,m:chosen.length}));
  tested++;
 }
}
return {tested,branches};
})());
```
