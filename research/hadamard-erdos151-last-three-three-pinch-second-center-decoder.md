# The last low-book pinch (3,3) is removable: marked second-center decoder

2026-12-22. We close the remaining low-book pinch branch in the degree-nine K4-free NAE selector reduction. This does NOT automatically settle the nonsurface four-page edges, isolated high-face triangles or other cases of degree nine, much less general Erdős 151. Earlier low-book cases: [one/three](https://github.com/eliottcassidy2000/math/commit/514138431a169b802a0d3fc9c6c10dd7efe1c1e8), [two/three](https://github.com/eliottcassidy2000/math/commit/49ce6bf57c4cb879b7eb0d85e8bcf4d5efa565dd), [two/two](https://github.com/eliottcassidy2000/math/commit/be532ae5e9277af82b53cbf4e37ee325c79483f9), and the five-star compiler.

## 1. Exact actual-source guard

Use the actual 328 type-local projected states with two low exterior ports. Test all 645,504 ordered pairs and six high-mate triple identifications against all 282 minimal opposite relations, both possible bijections on each low seam, using two 64-bit phase relations. There are 115,230 distinct relation pairs and 152 potentially failing source trials. Each potentially failing high pair has at least one rim of type Y: {p,q}={14,9}, l=9 (middle and isolate); the other is either Y or X: {p,q}={9,1} or {9,9}, l=6 or 10 (both normals or one normal and isolate). Both orientations included. For each of four X variants there are 16 trials in each orientation, four each under triple permutations 132,231,312,321. The Y-Y pair gives 24, four per permutation. Replay the five-star relation compiler as in the preceding two/three result; use 64-bit BigInt relation values or two 32-bit halves. Testing against opposite minima is valid by monotonicity.

Let high sides ab,cd have external triples U,V, and the low sides ad,bc now each have two exterior shared sites. Use notation H_i (mask14), L_i (mask9) for Y rims; X-arm masks attach to the middle and possibly the isolate. Each high pair has at most one X.

## 2. All Y or one X

### All Y, disjoint U,V
The two low seams necessarily cross-identify each P3 middle with the other's isolate. Write isolates u_a,u_b in U, v_c,v_d in V; middles t_a=v_d,t_b=v_c,t_c=u_b,t_d=u_a. Opposite rims cannot share their H-arm designation: such an arm sees six distinct triple sites as well as four center-collar neighbors. Hence H_a=L_c,L_a=H_c and H_b=L_d,L_b=H_d. Since H_a does not see t_a and L_c sees v_c, v_d is different from v_c; symmetrically u_a differs from u_b.

At u_b the eight named neighbors are a,b,c,H_b,L_b,L_c and the two V normals at c. b,c are adjacent degree4 sites in its link; the two shores are {a,c,H_b,L_b} and {b,L_c,V normals}. The ninth site must meet at least two sites in each shore and cannot meet b,c. It cannot meet a, whose full nine known neighbors contain no new neighbor of u_b (t_a is already one of the V normals, the U triple is independent, d has middle u_a≠u_b, H_c does not see u_b). Thus the ninth must meet H_b,L_b. But L_b=H_d sees all V, so it cannot meet either V normal without a triangle in the link. Only L_c is left in the second shore, contradiction.

### All Y, intersecting U,V
The intersection is a single site w, necessarily the isolate at all four rims, and t_a=t_d, t_b=t_c. All four arms see w, and all four rims are its high sites with rim C4. Thus w is a second pinch center with exactly the same exterior four arms as o, plus its own private hub (which may equal o's hub). Remove both centers and four rims. At each rim its reduced exterior link is bipartite: the P3 middle and H arm take phase p_i, the L arm and two normals take 1-p_i. Choose p_a=p_c=1,p_b=p_d=0. Every rim edge has opposite colors at shared exterior sites. At both centers color arms1 and hub0, center-rim edges0, rim edges1. All triangles are safe.

### One X, say at a
The low side ad is X-Y; both a low sites lie in U, so one must be d's isolate w in V, and the other d's middle t_d outside V. The Y-Y low bc bounds |U∩V|≤1, so w is the sole intersection, b,c also have isolate w and t_b=t_c. Both arms at c see w, so a's X mask is {9,9}, w its isolate, l=10. Then w is again a second high-C4 center, same as above. Delete o,w and rims. At a exterior arms and U normals1, middle0. At b,c,d use Y phases 1,0,1 respectively. On high ab,cd and low bc external colors are opposite; low ad's remaining common site t_d carries color1 at both ends. At both centers arms0, hub1, center-rim edges1, rim edges0. This safely extends any frozen exterior coloring. It uses the same six vertices as the all-Y repair but the opposite center phase.

## 3. Two X

If adjacent along a low edge they would share two sites of U∩V, whereas the opposite Y-Y low edge can share at most one; impossible. They must be opposite, say a,c are X. Each low seam is X-Y and forces exactly one shared site w∈U∩V (the isolate at b,d) and the other shared site the middle t_d∈U or t_b∈V. Therefore U={w,u,U0}, V={w,v,V0}, with u=t_d, v=t_b. The X P3 middles A,C lie outside U and V, since any further common site on ad/bc violates book3; they may coincide. At b,d the H arms must be swapped: otherwise the shared L-arm would see t_d=u (through d) but b's low mask9 excludes its normal u. Write J=H_b=L_d and K=H_d=L_b. Write E,F for the common a/c arm pair. w is either normal at both X rims (no E/F spoke) or isolate at both (same subset of E/F attaches); mixed normal/isolate impossible since E,F physically match.

Remove o,w and the four rims. The w reduced exterior link is triangle-free, with at most five vertices. Such a graph always permits spoke coloring for arbitrary frozen colors: bipartite graphs permit proper coloring; the sole nonbipartite possibility is C5, color with one monochromatic comparison and choose its common spoke color opposite that edge's frozen value. It suffices to extend ANY resulting assignment at w on the known common exterior neighbors:
- J,K always;
- if w normal at both X rims, A,C;
- if w isolate at both X rims, the nonempty subset of E,F actually adjacent to w.
No other w exterior neighbor meets a rim, because every rim has a complete named chart; no w-o edge. Extra w-neighbors may coincide with the center hub or remote sites without affecting this interface.

The reduced exterior charts at b,d have edges J-u,J-U0,K-v,v-u,v-U0 and K-v,K-V0,J-u,u-v,u-V0 respectively. The X a/c charts have each arm to its middle, each indicated arm to its isolate if that isolate is not w, and the middle to the remaining normal sites. For fixed w projection enumerate proper spoke colorings of these four charts, the uniform center-o phase, and the two internal center-edge permissions at each rim. For each low/high rim edge a color must avoid the constraints from all its shared exterior sites and both center triangles. The following exact replay permits all 928 w projections across 78 chart/identity words, not merely those physically attainable. Every one extends. The remaining outside colors are arbitrary. 

```js
const B=xs=>xs.reduce((s,x)=>s|1<<x,0);
const mk=(V,E)=>{let out=[];for(let m=0;m<1<<V.length;m++)
 if(E.every(([x,y])=>(m>>V.indexOf(x)&1)!==(m>>V.indexOf(y)&1)))
  out.push(B(V.filter((x,i)=>m>>i&1)));return out};
const armA=[0,1],armB=[2,3];
// E,F,J,K,u,U0,v,V0,A,C,w = 0,...,10
function rimX(side,iso,armMask,mid){
 let triple=side===0?[4,5,10]:[6,7,10];
 let V=[0,1,...triple.filter(x=>x!==10),mid],E=[];
 for(let i of [0,1]){E.push([i,mid]);if(armMask>>i&1&&iso!==10)E.push([i,iso])}
 for(let x of triple)if(x!==10&&x!==iso)E.push([mid,x]);
 return {V,E,bank:mk(V,E)}
}
const b={V:[2,3,4,5,6],E:[[2,4],[2,5],[3,6],[6,4],[6,5]]},
 d={V:[2,3,6,7,4],E:[[3,6],[3,7],[2,4],[4,6],[4,7]]};
for(let r of [b,d])r.bank=mk(r.V,r.E);
function avail(x,y,mask){return ((x&y&mask)?0:2)|((~x&~y&mask)?0:1)}
let count=0,words=0;
function test(isoA,isoC,armMaskA,armMaskC,coincide){
 let midC=coincide?8:9,a=rimX(0,isoA,armMaskA,8),c=rimX(1,isoC,armMaskC,midC);
 let wV=[...new Set([2,3,...(isoA===10?[0,1].filter(i=>armMaskA>>i&1):[8,midC])])];
 count++;
 for(let wm=0;wm<1<<wV.length;wm++){
  words++;let w=B(wV.filter((x,i)=>wm>>i&1)),pass=false;
  for(let s=0;s<2&&!pass;s++){
   let o=s?15:0;
   const banks=[a,b,c,d].map((r,i)=>r.bank.flatMap(x=>{
    let ao=avail(x,o,B(i%2===0?armA:armB)),
        aw=avail(x,w,B(r.V.filter(z=>wV.includes(z))));
    let z=[];for(let h=0;h<2;h++)if(ao>>h&1)for(let k=0;k<2;k++)
     if(aw>>k&1)z.push({x,h,k});return z
   }));
   function adj(r,t,i){let j=(i+1)%4,
    mask=B([a,b,c,d][i].V.filter(z=>[a,b,c,d][j].V.includes(z))),
    ds=avail(r.x,t.x,mask);
    if(r.h===t.h)ds&=1<<(1-r.h);if(r.k===t.k)ds&=1<<(1-r.k);return !!ds}
   for(let A of banks[0])for(let B of banks[1])if(adj(A,B,0))
    for(let C of banks[2])if(adj(B,C,1))for(let D of banks[3])
     if(adj(C,D,2)&&adj(D,A,3))pass=true
  }
  if(!pass)throw Error(JSON.stringify({isoA,isoC,armMaskA,armMaskC,coincide,wm}))
 }
}
for(let i of [4,5,10])for(let j of [6,7,10])for(let m of [1,2,3])for(let n of [1,2,3])
 for(let t of [false,true])if((i===10)===(j===10)&&(i!==10||m===n))test(i,j,m,n,t);
console.log({count,words}); // 78,928
```

Every internal triangle is a rim edge plus one center. The low rim and high rim exterior constraints are the exact intersection of the two rim charts, not all cross-comparisons. Thus this completes the last case of the pinch repair.

## 4. Poveda's new manuscript and our reconstruction program

The attached manuscript is Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf). The introduction's bounded-model equality (Upsilon) deliberately separates covering (Lemma 2.12) from a factor map that really hits every named object (Lemma 2.17). In Section 3 synchronized complementary trees separate disjointness from coverage. This proof's concrete finite analogue is the separation of the 152 *possible* projected bank failures from their actual physical lifts. The shared isolate w is a genuinely recovered second center, not a guessed rank; its exterior read of at most five sites can be lifted for every compatible projection. The calculation is a finite result in graph theory, not an inference of Tower Sealing or an absolute shtuka theorem from it.

Connections to old work: [Frobenius carry and finite logarithm specialization](https://github.com/eliottcassidy2000/math/commit/23a92d7e98d7cff63804fe17c699f9c255ca9439) is a literal local decoder; [March Segre-Veronese tournament coordinates](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858) retains the pair-product coordinates; [October triangle-fold shuffles](https://github.com/eliottcassidy2000/math/commit/0f700a8e2aefd4bf9444da70d3e55f953a43789c) uses actual face maps instead of unmarked type totals. The six-star reconstruction exploits the same distinction, with w read first and full rim completion second.
