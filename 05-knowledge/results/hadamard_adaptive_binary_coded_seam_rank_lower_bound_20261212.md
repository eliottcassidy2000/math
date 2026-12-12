# Adaptive binary seam calibration still needs rank m−1

The [fixed-bank coded lower bound](https://github.com/eliottcassidy2000/math/commit/bd2ef7a135a34096e99c589c836806fe6ff8f32b) can be upgraded to **deterministic adaptive** neutral observers, over the binary base field, for all sufficiently large m. It also holds at m=7,8,9,10 by explicit controls. The distinction is that the reference board below is fixed *before* any coded contacts are chosen. Directions may be picked after seeing any earlier baseline, singleton, or pair reading; extension coefficients are counted by the rank of all of their binary component directions, on both sides together. The model does not allow higher-arity queries or probes into private coordinates.

## Fixed transcript, then a hidden plane

Use the [square-zero twin module](fermat_simple_seam_pair_spectral_reconstruction_20261212.md) with the two interaction graphs C and its binary complement. Suppose an adaptive reader uses combined base-field rank at most m−2 on this reference board. Choose independent binary vectors a,b orthogonal to the entire attained contact span, and put D=ab^T+ba^T. The rival uses C+D and its complement. The change in the port resolvent is t^(-2)D on both sides, with zero diagonal. It kills all chosen observer contacts. Therefore baseline, singleton and pair readings with observers, including two observers, are identical. In ordinary parallel pair reads, toggling a binary entry of C merely swaps the two local factors since the other side is complementary. Thus all original reads through pairs also agree. This keeps the entire adaptive transcript fixed by induction.

By [the complementary seam norm law](https://github.com/eliottcassidy2000/math/commit/0f1b7ed222c4413cd9081bec155e3d8a0c861acb), an induced P4 change on any four ports separates the two old pencils. It remains to choose one C simultaneously detecting every nonzero rank-two D.

## One random reference works against all hidden planes

Choose C uniformly at random. A rank-two D is a complete tripartite interaction graph on its three nonzero coordinate labels (a_i,b_i); the zero label is an isolate class. Two local facts about a four-point P4 test suffice. Both are checked by the 64 ordinary graphs on four labels in the replay.

* If one of two disjoint pairs is a D-edge, condition on C's values on both of those pairs. For any possible D labels on the four vertices, at least four of the 16 assignments of the four cross edges change the P4 bit.
* If D on the card is a star centered at v, condition on all three incident C values. Toggling just one or two changes the P4 bit for at least two of the eight assignments on the other vertices. If all three are toggled and the incident values are mixed, at least four assignments do so.

Here are three exhaustive regimes. Fix H=20.

1. **H disjoint D-edges.** Use them as disjoint anchor pairs, and pair up the remaining vertices as reservoir pairs. Condition on each anchor and reservoir edge value. Each anchor/reservoir card has four private cross edges; the sets of cross edges are disjoint across all these cards. For one D the failure probability is at most (3/4)^(H floor((m−2H)/2)). There are at most 4^m choices of coordinate labels, and this bound beats that union.
2. **At most 2H nonzero labels.** There are O_H(m^(2H)) possible D. Use one anchor as above and all reservoir pairs; the exponential estimate beats this polynomial union.
3. **Fewer than H disjoint D-edges, but more than 2H nonzero labels.** Take a maximal matching. Its unmatched nonzero vertices must have the same nonzero label, as otherwise they would contain another D-edge. Call their label A. There is a vertex v of another nonzero label since D is nonzero; exclude v and at most 2H other exceptional vertices to obtain W, containing only label A and zeros. On cards made of v and triples from W the switch is a star at v with some nonempty toggled set T⊂W.

For the last regime, we can simultaneously control every v, every such W, and every nonempty T. With probability tending to one all rows of C have at least m/3 zeros and m/3 ones off the diagonal; each row separately has an exponentially small failure probability. In analyzing a fixed v, condition only on its row, satisfying this bound. If |T|<=|W|/2, use triples with one element in T and two in W−T. There are Omega(|T|m²) such triples; each edge lies in at most m triples, so greedily obtain Omega(|T|m) edge-disjoint triples. The unfixed edges of each triple are independent and each test succeeds with probability at least 1/4. Summing exp(−const*|T|m) against binomial(m,|T|) tends to zero exponentially. If |T|>|W|/2 and the complement has at least m/16 sites, use triples with two in T and one in its complement, obtaining Omega(m²) independent tests. If its complement is smaller, the toggled set itself contains Omega(m) zeros and ones from the original row. Take mixed triples within T, again obtaining Omega(m²) independent tests using the second local fact. The union over at most 2^m sets and polynomially many v and excluded-vertex lists still tends to zero. Together the regimes prove existence of a fixed reference graph.

Thus binary adaptivity does not lower the m−1 worst-case rank threshold in this interface once m is large. The nonadaptive coordinate-tag or coded upper bound already attains it. No claim is made here for an arbitrary larger base field or for smaller widths not explicitly covered.

## Exact controls

The replay verifies both local minimum counts and produces a single C at each of sizes 7–10, then tests all 231,148 two-dimensional planes across those four successful boards (unique binary generator pair per plane).
```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function f(g){const d=[0,0,0,0];let k=0;E.forEach(([i,j],e)=>{if(g>>e&1){d[i]++;d[j]++;k++;}});return +(k===3&&d.every(x=>x===1||x===2));}
const P=Array.from({length:64},(_,i)=>f(i));
function dg(c){return E.reduce((z,[i,j],k)=>z|((+(c[i]&&c[j]&&c[i]!==c[j]))<<k),0);}
let mins=[8,16,8];
for(let a=0;a<4;a++)for(let b=0;b<4;b++){
 const d=dg([1,2,a,b]);
 for(let v=0;v<4;v++){let n=0;for(let x=0;x<64;x++)if((x&1)===(v&1)&&(x>>5&1)===(v>>1))n+=P[x]^P[x^d];mins[1]=Math.min(mins[1],n);}
}
for(let d=1;d<8;d++)for(let a=0;a<8;a++){
 let n=0;for(let b=0;b<8;b++)n+=P[a+8*b]^P[(a^d)+8*b];
 if(d<7)mins[0]=Math.min(mins[0],n);
 else if(a&&a<7)mins[2]=Math.min(mins[2],n);
}
if(String(mins)!=="2,4,4")throw Error(mins);
let seed=123457;
const rn=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1;};
for(const m of [7,8,9,10]){
 const lim=1<<m, cards=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)for(let l=k+1;l<m;l++)cards.push([i,j,k,l]);
 const x2=cards.map(A=>E.map(([i,j])=>[A[i],A[j]])),test=[];
 for(let tries=1;tries<=40;tries++){
  const C=Array(m).fill(0);
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(rn()){C[i]|=1<<j;C[j]|=1<<i;}
  const fcard=x2.map(T=>T.reduce((z,[i,j],k)=>z|((C[i]>>j&1)<<k),0));
  let count=0,bad=0;
  for(let a=1;a<lim;a++)for(let b=a+1;b<lim;b++)if((a^b)>b){
   count++;let ok=false;
   for(let t=0;t<cards.length;t++){let mask=0;for(let j=0;j<6;j++){const [u,v]=x2[t][j];mask|=((((a>>u)&(b>>v))^((b>>u)&(a>>v)))&1)<<j;}
    if(P[fcard[t]]!==P[fcard[t]^mask]){ok=true;break;}}
   bad+=+!ok;
  }
  if(!bad){test.push({m,tries,count,C});break;}
 }
 console.log({m,found:test});
}
```
