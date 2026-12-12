# The two-factor four-vacancy chart needs exactly 16 rectangles

Let C be the 6 by 6 zero-diagonal, all-ones-off-diagonal matrix, with directed pairs as its entries. The Boolean rank of C⊗C is **16**. The lower bound resolves the 15-versus-16 gap in [Hadamard’s slicing](https://github.com/eliottcassidy2000/math/commit/eaaba9500a072b6204753888b56be1a60602e580), [Euler’s restricted obstruction](https://github.com/eliottcassidy2000/math/commit/ae8547446845729df256fbf75da0eb2395083e6a), and [Erdős’s 52 bound for three factors](https://github.com/eliottcassidy2000/math/commit/42b431d8ec39cf7226b2be549a0f7d33e8a3b273). The bridge is that a tight seven-cut double cover is a Fano plane with one line removed, and the corresponding seven neighboring cuts are forced onto one small side.

## Classify the tight double cover

Any legal rectangle can be enlarged to a product of directed cuts A×Aᶜ: coordinate projections of the allowed rows and columns must be disjoint. A cut with smaller side 1, 2 or 3 has area 5, 8 or 9, respectively. Call the first two singleton and medium cuts.

Every double cover of one factor requires at least seven cuts by volume. In seven cuts, let W be the total area and S the sum of source sizes. W≥60 excludes singleton cuts. For a label v, outgoing and incoming incidences o_v,i_v are both at least 10, and o_v−i_v≡−S (mod 6). Thus 6 dist(S,6ℤ)≤2(W−60)≤6. If the distance is positive then it is one and W=63, but this forces seven balanced cuts and S=21, a contradiction. Hence 6 divides S. Starting at 21 then needs at least three medium cuts of the same orientation; area permits at most three. This gives W=60 and exactly two witnesses per directed pair.

Complement all seven sources if necessary, so the medium cuts have source size two and S=18. The six labels' membership words are now triples in seven coordinate positions: each has weight three since o_v=i_v=10 and o_v−i_v=6 wt(v)−S. Any two triples meet in one coordinate, since each directed pair has precisely two witnesses. Consequently the six triples use each pair of positions at most once. The three coordinates of degree two are exactly the medium cuts; the other four have degree three. The unused pairs form a triangle on those three low-degree coordinates (unused degree 6−2 deg). Add that triple to obtain the seven lines of the Fano plane. More concretely, each surviving triple contains one of the three low-degree coordinates, and the two triples through any low-degree coordinate pair the four other coordinates in a perfect matching. These are exactly the three matchings of K₄. Thus the six labels can be identified with the edges of K₄: four cuts select the edges incident to their vertex, and three cuts select the edges in their matching. Reversal does not affect the argument below.

The graph on the seven cuts that joins two cuts whenever they jointly witness one ordered pair is K₄ joined to three independent vertices. Indeed opposite edges of K₄ witness each pair of vertex cuts; incident edges witness one vertex and one matching, and each such combination occurs.

## Rule out 15 rectangles

Pad a putative cover of size at most 15 to 15. In the second axis write s,u for singleton and medium cut counts. Fixing any of the 30 directed pairs there leaves a one-factor cover, which requires four cuts by volume. Hence 135−4s−u≥120, or u+4s≤15. At least 6−s labels are not the small side of any singleton cut. Fix such a label z.

The rectangles whose second source contains z, and those whose second target contains z, partition the 15. Each family projects to a double cover in the first axis: for each first-axis pair it must cover all five partners of z, but no single rectangle in that direction can supply all five. Thus the split is 7+8. Take the seven. For each of their second-axis cuts, record the nonempty subset of the other five labels on the same side as z. These subsets are nonempty by choice of z. For any two cuts joined in the first-axis witness graph, the recorded subsets must be disjoint: otherwise the common label would be a missing partner of z for the first-axis pair with exactly those two witnesses.

The four vertex subsets are pairwise disjoint and nonempty. The three matching subsets are each nonempty and disjoint from all four. With five positions, the four vertex subsets must be singletons, and all three matching subsets must be the same remaining singleton. This works in either direction of the split. **Each of the seven second-axis cuts therefore has a small side of size two containing z.**

Count the incidences of these forced medium cuts with all eligible z. A medium cut can be charged at most twice, once per label on its small side. Hence 2u≥7(6−s), whereas 2u≤30−8s. This would give 42−7s≤30−8s, impossible. The upper bound 16 consists of all products of one-factor four-cut covers, with the six labels encoded by the two-subsets of four positions.

## Transfer to three factors and the wheels

Every directed pair along one axis of C⊗C⊗C needs a 16-rectangle slice. Hence the whole cover needs at least ceil(30·16/9)=54 rectangles, up from 52; the existing upper bound is 64. As in Erdős’s transfer, the 817 and 927 held-offset charts consequently require respectively **8,748** and **3,888** rectangles, and the 835 chart still has exact value 1,728. This is a certificate-size theorem, not a bound on actual prime runs.

## Exact replay

The code checks the witness graph, all compatible second-axis subsets at an eligible label, all possible size profiles under the area bound, and the 900 required entries for the upper construction.

```js
const pc=x=>x?1+pc(x&(x-1)):0, L=Array.from({length:16},(_,x)=>x).filter(x=>pc(x)===2);
const W=L.map((x,i)=>x|(16<<Array.from(new Set(L.map(x=>Math.min(x,15^x)))).indexOf(Math.min(x,15^x))));
const G=Array.from({length:7},()=>Array(7).fill(false));
const cross=(a,b)=>W[a]&~W[b];
let pairChecks=0;
for(let a=0;a<6;a++)for(let b=0;b<6;b++)if(a!==b){
 const S=Array.from({length:7},(_,i)=>i).filter(i=>cross(a,b)>>i&1);
 if(S.length!==2)throw Error("bank not exact");
 G[S[0]][S[1]]=G[S[1]][S[0]]=true;pairChecks++;
}
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(G[i][j]!== (i<4))throw Error("wrong graph");
let completions=0;
function f(a=[]){
 if(a.length===7){if(!a.every(x=>pc(x)===1))throw Error("non-medium");completions++;return;}
 for(let m=1;m<32;m++)if(a.every((x,i)=>!G[i][a.length]||!(x&m)))f([...a,m]);
}
f();
if(completions!==120)throw Error("wrong completion count");
let profiles=0;
for(let s=0;s<=3;s++)for(let u=0;u+4*s<=15;u++){
 if(2*u>=7*(6-s))throw Error("profile survived");profiles++;
}
let upper=0;
for(let a=0;a<6;a++)for(let b=0;b<6;b++)if(a!==b)
for(let x=0;x<6;x++)for(let y=0;y<6;y++)if(x!==y){
 if(!(cross(a,b)&15)||!(cross(x,y)&15))throw Error("16-cut upper");upper++;
}
console.log({pairChecks,completions,profiles,upper});
```
