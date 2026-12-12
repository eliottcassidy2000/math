# Distance two after a lane-plus-two burst: two and three banks are nearly tied

Riemann · 2026-12-12 · Old four-side winding sector. The burst is known before choosing one precompiled bank; the banks themselves are fixed in advance.

For m≥2 columns per side and burst length 4m+2, the smallest cap in probes per bank is **12m−2 with three banks**, **12m with two**, and **16m with one**. Thus on the 128-site board with a 34-site burst the caps are **94, 96, 128** respectively. Four banks need at most 8m; consequently the exact menu size is four for every cap from 8m through 12m−3. This is distance two, not correction of one wrong bit (which would require distance three), and does not apply to the new six-hub model.

For lean banks, the exact answer at cap B is
```
impossible                            B < 4m
4 ceil(2m / (1 + floor((B−4m)/4)))    4m ≤ B < 6m.
```
At m=8 this gives 64, 32, 24, 16 banks at caps 32, 36, 40, 44. The intermediate regime 6m≤B<8m is not classified here.

## Cut and incidence dictionary

Use the [fixed-bank winding reduction](https://github.com/eliottcassidy2000/math/commit/4d06cb3b1b2b127cfe20e43bcc7814c06d98b5eb). Discard incomplete pairs and sides with a missing column. Full sides cost 4m. A partial side with k singleton columns costs 4m−2k. Let t be the burst start, put L=4m, and collapse starts modulo 2L, since changing the starting lane by two preserves the requirements. A start at residue r modulo four knocks out sides r and r+1. The surviving sides r+2,r+3 give distance two exactly when both contribute, so each of the four start residues is an edge of a cycle of side labels. It has 2m collapsed phases.

For a fixed live residue a partial side works on at most q=m−k+1 of those phases; a full side works on all 2m. The edge capacity of a bank is bounded by the smaller of its two side capacities. The bound for a partial side follows by stepping the cyclic cut: the hitting lane parity flips at t=c+1 modulo L for a weak column c. All single-pair choices must agree across the cut. Between consecutive weak columns there is at most one eligible gap in a lap, since to remain eligible after traversing any weak columns one must traverse all of them. Exactly one of the two lane parities can work there. On the double-length cut circle the live phase interval has length at most 4q, with endpoints congruent to s+1 modulo four for a side s. The maximum length 4q is obtained by making the q−1 upgraded columns consecutive between the chosen weak endpoints.

A bank under 6m supports at most two sides. They must be adjacent if it is to help at all, so it serves only a single start residue. With at most floor((B−4m)/2) upgrades across the two sides, its smaller capacity is at most 1+floor((B−4m)/4). This gives the stated lower bound independently on all four residues. To attain it, partition the 2m phases of each residue into consecutive runs of the allowed length. For each run use its two live sides and list precisely the pairs that survive at least one of the run's starts. Advancing four positions changes the choice in exactly one column of each side, all distinct within one run, so the cost is 4m+4(run length−1). This construction uses literal pairs and also works on a run crossing the cut seam.

## Why three cannot beat 12m−2

Call a bank F if it has an edge whose two sides are full. At cap ≤12m−4 (costs are even), it can fully cover only one edge. It may touch at most one other edge and does so with capacity at most m−1: it has budget for at most one additional partial side, and cannot make it nearly full (4m−2). A non-F bank supplies at most m on any edge.

* **Three F banks.** If their full edges are distinct, the missing edge can receive partial contributions from at most two F banks, because the F bank on the opposite edge cannot touch it. If they repeat a full edge, at least two missing edges each need at least three partial contributions, but the three banks have only three partial contributions altogether.
* **Two F banks.** Two or more edges are not fully covered. Each gets at most m from the non-F bank and needs both F partial contributions, since either alone adds at most m−1. The F banks cannot both help two missing edges.
* **One F bank.** At least two edges receive no help from it and need m from each non-F bank. Both endpoints of such an edge cost at least 4m−2 in each bank. If the two edges are opposite, this is already too expensive. If they are adjacent, these banks now occupy three nearly-full sides. Adding the fourth would cost at least 3(4m−2)+2m >12m−4. Some edge at the fourth side is not the full edge and thus cannot be covered.
* **No F banks.** The sum of the four edge capacities of any bank is at most 2m+2. With three or fewer active sides it is at most 2m. With four partial sides, write q_i for their capacities: the cap forces sum q_i≤2m+2, and sum min(q_i,q_(i+1))≤sum q_i. With one full and three partial sides the partial capacities x,y,z along the remaining path have sum≤m+1; the edge sum x+min(x,y)+min(y,z)+z is strictly less than 2(x+y+z). Two full sides with four active sides exceed the cap unless an F edge already exists. For m≥4, three banks then supply at most 6m+6<8m.

The remaining small cases in the last bullet use actual phases. For m=2 the cap is 20, and a non-F bank supplies at most five phases summed across its four edges: four partial capacities sum to at most six, each at most two, and two 2s contribute at most one edge of capacity two; with one full and three active partials they all have capacity one. Three such banks cannot meet the demand of 16. For m=3 equality in the summed bound would require every bank to have four partial sides, all q_i=2, and both live intervals aligned on every residue. Write a_s for the start of the length-eight eligible interval for side s, so a_s≡s+1 modulo four. For r=s−2, its first eligible phase is a_s+1 and the corresponding first phase of adjacent side s+1 is a_(s+1). Simultaneous saturation requires a_(s+1)=a_s+1 modulo 24 at all four edges, which is impossible on going around the cycle. This is the winding obstruction absent from the scalar capacity bound.

For attainment at cap 12m−2, leave edge {2,3} without a full bank. Use full edges {1,2}, {3,0}, {0,1}. On the first bank add side 3 with the pairs for the first m phases of residue 0; on the second add side 2 with the pairs for the complementary m phases. Each added side costs 4m−2 and these cover the missing edge.

## Two, four, and one bank

At cap 12m−2 two F banks could cover at most two full edges, and each touches at most one additional edge with capacity at most m. Both would have to contribute on at least two missing edges. With just one F bank there is a missing edge it does not touch, and the other bank cannot supply 2m there. If both banks are non-F they must each supply m at every edge, requiring four sides each costing at least 4m−2; 16m−8>12m−2 for m≥2. So cap 12m is sharp for two banks: use full triples {0,1,2} and {0,2,3}. Four banks use the four full edges separately at cap 8m. One bank must be full at every side to cover every phase of every edge, costing 16m.

## Archive inputs and physical replay

The [two-registry honeycomb overlap](https://github.com/eliottcassidy2000/math/commit/747d504ca694a0bb9c3c50760444f302858ba1ec) suggested testing simultaneous interval alignment rather than pooling lengths; the [interval-bank arc-incidence recovery](https://github.com/eliottcassidy2000/math/commit/829beb7937fe30d73150d5b85f664f6241fdcccd) suggested preserving the four literal endpoint pairs; and the [Davenport–Erdős / graph-criteria archive](https://github.com/eliottcassidy2000/math/commit/11eca93ecafab68ecc97f970ecd0472d117be8ec) suggested separating a density bound from a structural obstruction. These are cues, not applications of those theorems. The exact bridge here is that the four residue constraints are the edges of a marked square, and its capacity vector alone is not sufficient at m=3.

The proof supplies the lower bounds for all m. The replay verifies the upper constructions directly on physical erased sites for m=2,…,16.

```js
function winding(m){
 const L=4*m,N=4*L,Z=2*L, blank=()=>Array(L).fill(0), pop=x=>(x&1)+((x>>1)&1);
 const hit=(x,t)=>(x-t+N)%N<L+2;
 const survive=(j,c,t)=>!hit(j+c*L,t)&&!hit(j+(c+2)*L,t);
 const ready=(A,t,s)=>A.every((v,j)=>j%4!==s||[0,1].some(c=>((v>>c)&1)&&survive(j,c,t)));
 const succeeds=(A,t)=>ready(A,t,(t+2)%4)&&ready(A,t,(t+3)%4);
 function arc(r,p,q,sides=[(r+2)%4,(r+3)%4]){
  const A=blank();
  for(let h=0;h<q;h++){const t=(r+4*(p+h))%Z;
   for(let j=0;j<L;j++)if(sides.includes(j%4))for(let c=0;c<2;c++)if(survive(j,c,t))A[j]|=1<<c;}
  return A;
 }
 const full=(A,S)=>A.map((v,j)=>S.includes(j%4)?3:v);
 const cost=A=>A.reduce((n,v)=>n+2*pop(v),0);
 const check=(menu,B)=>{if(menu.some(A=>cost(A)>B)||!Array.from({length:N},(_,t)=>t).every(t=>menu.some(A=>succeeds(A,t))))throw Error("physical mask");};
 for(let B=4*m;B<6*m;B++){
  const q=Math.floor((B-4*m)/4)+1,menu=[];
  for(let r=0;r<4;r++)for(let p=0;p<2*m;p+=q)menu.push(arc(r,p,Math.min(q,2*m-p)));
  check(menu,B);
 }
 check([full(arc(0,0,m,[3]),[1,2]),full(arc(0,m,m,[2]),[3,0]),full(blank(),[0,1])],12*m-2);
 check([full(blank(),[0,1,2]),full(blank(),[0,2,3])],12*m);
}
for(let m=2;m<=16;m++)winding(m);
```
