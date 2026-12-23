# Deletion increments 26–40: exact all-order frontier from marked parent cut tensors

2026-12-23. PROVED exact finite-count frontier at all orders (conditional only on inherited completeness of the ordinary class input and published strong-minimum theorem). Extends [Cauchy S214 through24](https://github.com/eliottcassidy2000/each-problem/commit/97603f71cd157380eb449b2b5de2fdf7cb5a53a4). No unrestricted Chan–Pak claim.

## 1. All-order exhaustion without an order-nine class file

Use the [forced-shuffle theorem](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md). For increment 2k>0, h=H(Y−v)≤4k−1 and H(Y)≤6k−1. The marked strong component S of Y has h=g H(S−v), k=g d where d=(H(S)−H(S−v))/2, and g is a realizable odd external factor dividing k. Busch's published minimum, [source ledger](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/session197/unrestricted-target/PROOF.md), gives f(9)=75 and f(10)=125, increasing thereafter. For k≤20, H(S)≤119, hence order(S)≤9.

Instead of enumerating every ordinary order-nine class and then its vertices, enumerate the ORDINARY parent classes S−v through order8 and every incident orientation mask of one marked new vertex. Every marked strong S arises this way (extend the image of its deleted parent under an isomorphism). This retains the full marked vertex without an order-nine class census. All admissible external factors ≤20 are 1,3,5,9,11,13,15,17,19 by oddness and the established exclusion of 7; every listed factor has a literal witness in the small bank below. The order cut is exhaustive, not an observed stabilization.

## 2. Exact endpoint cut and min-cut oracle

For a fixed parent X on n sites let E[A,i] count Hamilton paths on A ending at i and S[A,i] those starting at i. Put e_i=E[X,i], s_i=S[X,i]. For i≠j let
`C_ij=Σ_(P⊂X, i∈P,j∉P) E[P,i] S[X−P,j]`.
This is a nonnegative literal count of ordered pairs of covering path segments. If O is the out-neighborhood of the inserted marked vertex, I=X−O, then EXACTLY
`H(X+v)=Σ_(i∈I)e_i+Σ_(j∈O)s_j+Σ_(i∈I,j∈O) C_ij`.
Decompose every Hamilton word at v; either one side is empty or both are nonempty, all choices counted once. This is a cut tensor obtained from two ordinary subset DP arrays in O(n²2^n); evaluation per incident mask costs O(n²), avoiding rerunning subset DP on the larger board. This proof is elementary and does not use cancellation. Credit the prior [one-apex odd-cycle weighted cut law](https://github.com/eliottcassidy2000/math/commit/cc617a5c12b0ac8c3b9534c76ca9b2491cb86e69) as a different exact decomposition of the same response (in odd-cycle coordinates it is twice a nonnegative directed cut without unary terms).

An additional exact consequence is a polynomial-time min-cut **after** the fixed-parent tensor is computed. Subtract H(X)=Σ e_i; the remaining increment is Σ_(j∈O)(s_j−e_j)+Σ_(i∈I,j∈O)C_ij. This is submodular in O and graph-representable: source shore O, arc j→i of capacity C_ij, positive unary costs on arcs j→sink, negative unary costs via an additive constant plus source→j arcs. Pinned orientation choices are forced by sufficiently large capacities. The inherited forced-shuffle theorem says the increment is positive iff some original arc points O→I. Thus the minimum positive increment for this fixed parent is obtained by taking one constrained min-cut for each ordered original arc, pinning its tail in O and head in I. Similarly a strong extension is exactly one with at least one outneighbor in the first SCC and one inneighbor in the last SCC; fix a pair of such sites and minimize over their cuts (distinct when first=last). This is a constructive polynomial mask optimizer given the exponential path tensor, not a binary-polynomial algorithm for Chan–Pak. Unlike #142's two-free-lane repair cost, the fixed tournament parent really has a submodular extension objective.

## 3. Eight new all-order rows

| Increment | All possible parent counts |
|---|---|
| 26 | 1, 3, 5, 11, 13, 15, 19, 23, 27, 29, 31, 33, 37, 39, 47, 49 |
| 28 | 5, 9, 13, 15, 23, 25, 27, 31, 33, 37, 41, 45, 53 |
| 30 | 1, 3, 5, 9, 11, 13, 15, 17, 19, 23, 25, 27, 29, 31, 33, 35, 39, 43, 45, 49, 51 |
| 32 | 1, 3, 5, 9, 11, 13, 17, 19, 23, 27, 33, 37, 39, 41, 45, 47, 51, 53 |
| 34 | 9, 11, 15, 17, 19, 23, 25, 27, 31, 33, 37, 39, 43, 45, 49, 51, 53, 59, 65 |
| 36 | 1, 5, 9, 13, 15, 17, 19, 23, 25, 29, 31, 33, 35, 37, 39, 41, 43, 45, 49, 51, 53, 55, 57, 59, 61 |
| 38 | 1, 3, 15, 19, 23, 25, 27, 29, 31, 33, 35, 37, 41, 43, 45, 49, 51, 53, 55, 57, 59, 61, 69 |
| 40 | 3, 5, 9, 11, 15, 17, 19, 25, 29, 31, 33, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 63, 65, 71 |

All twelve earlier rows reproduced exactly against Cauchy's table. The order-nine witnesses first enter at increment26, parent49; they are genuine marked extensions. 41,202 input boards from all labelled orders2..6 and inherited complete ordinary class lists7/8; 34,601 have H≤79; 2,219,766 masks tested (nonempty proper outsets); 338,519 passed the strong and positive small-increment filters. 2,000 direct extension-DP spot controls within this bank, and independent direct DP verified each of the 161 new parent/increment witnesses with its external factor.

## 4. Reproduction

Input files [classes7.rows](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/session212/cycle-levels/classes7.rows) and [classes8.rows](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/session212/cycle-levels/classes8.rows), 456/6880 ordinary classes, same complete inputs as Cauchy. No independent regeneration claimed. Given their text class7,class8, the following JS core reconstructs the results from endpoint DP. Factor witness table records rows (bit j=i→j) directly. The marked vertex is last in every listed core.

```js
function endpoints(A){
 let n=A.length,L=1<<n,E=new Int32Array(L*n),S=new Int32Array(L*n);
 for(let m=1;m<L;m++)for(let i=0;i<n;i++)if(m>>i&1){
  let r=m^(1<<i);if(!r){E[m*n+i]=S[m*n+i]=1;continue;}
  for(let j=0;j<n;j++)if(r>>j&1){
   if(A[j]>>i&1)E[m*n+i]+=E[r*n+j];
   if(A[i]>>j&1)S[m*n+i]+=S[r*n+j];
  }
 }
 return {E,S,h:E.slice((L-1)*n).reduce((a,b)=>a+b,0)};
}
function strong(A){
 let n=A.length,F=(1<<n)-1;
 for(let rev=0;rev<2;rev++){
  let seen=1<<(n-1),prev;
  do{prev=seen;for(let i=0;i<n;i++)if(seen>>i&1)
    seen|=rev?(F^A[i]^(1<<i)):A[i];}while(seen!==prev);
  if(seen!==F)return false;
 }return true;
}
let bank=Array.from({length:21},()=>new Map()),fac=new Map([[1,[0]]]);
function process(A){
 let n=A.length,L=1<<n,F=L-1,{E,S,h}=endpoints(A);
 if(h<=20&&!fac.has(h))fac.set(h,A.slice());if(h>79)return;
 let C=new Int32Array(n*n);
 for(let m=1;m<F;m++){
  let q=F^m;
  for(let i=0;i<n;i++)if(m>>i&1)
   for(let j=0;j<n;j++)if(q>>j&1)C[i*n+j]+=E[m*n+i]*S[q*n+j];
 }
 for(let o=1;o<F;o++){
  let H=0;
  for(let i=0;i<n;i++){
   if(o>>i&1)H+=S[F*n+i];
   else{H+=E[F*n+i];for(let j=0;j<n;j++)if(o>>j&1)H+=C[i*n+j];}
  }
  let k=(H-h)/2;
  if(k<1||k>20||h>4*k-1)continue;
  let T=A.map((row,i)=>row|((o>>i&1)?0:1<<n)).concat(o);
  if(!strong(T))continue;
  if(!bank[k].has(h))bank[k].set(h,{A:T,v:n,g:1});
 }
}
for(let n=2;n<=6;n++){
 let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let m=0;m<(1<<pairs.length);m++){
  let A=Array(n).fill(0);
  pairs.forEach(([i,j],t)=>{if(m>>t&1)A[i]|=1<<j;else A[j]|=1<<i;});
  process(A);
 }
}
for(let file of [class7,class8])for(let line of file.trim().split("\n"))
 process(line.trim().split(/\s+/).map(Number));
for(let k=1;k<=20;k++){
 let a=new Set();
 for(let [g,G] of fac)if(g%2&&k%g===0)
  for(let [h,w] of bank[k/g])a.add(h*g);
 console.log(2*k,[...a].sort((a,b)=>a-b));
}
```
External factor witnesses:
```json
{"1":[0],"3":[4,1,2],"5":[8,1,3,6],"9":[16,1,3,7,14],"11":[24,1,3,6,14],"13":[18,8,3,5,14],"15":[16,9,3,5,14],"17":[32,1,3,7,15,30],"19":[40,1,3,6,15,30]}
```
New witness inventory, keyed by k (half increment) then h:
```json
{"13":{"1":{"A":[64,1,67,71,79,31,34],"v":6,"g":1},"3":{"A":[10,32,35,38,15,17],"v":5,"g":1},"5":{"A":[40,1,35,38,15,18],"v":5,"g":1},"11":{"A":[24,33,35,6,46,9],"v":5,"g":1},"13":{"A":[4,1,2],"v":2,"g":13},"15":{"A":[24,17,35,38,44,3],"v":5,"g":1},"19":{"A":[104,1,3,6,15,94,30],"v":6,"g":1},"23":{"A":[48,1,3,7,78,30,47],"v":6,"g":1},"27":{"A":[2,132,193,135,143,159,187,1],"v":7,"g":1},"29":{"A":[116,17,66,71,76,94,2],"v":6,"g":1},"31":{"A":[2,132,137,147,199,159,175,1],"v":7,"g":1},"33":{"A":[98,16,67,71,77,94,2],"v":6,"g":1},"37":{"A":[130,8,139,225,143,151,183,2],"v":7,"g":1},"39":{"A":[4,9,10,1],"v":3,"g":13},"47":{"A":[4,133,224,135,143,155,187,1],"v":7,"g":1},"49":{"A":[2,8,3,21,391,287,319,367,15],"v":8,"g":1}},"14":{"5":{"A":[8,33,35,38,15,17],"v":5,"g":1},"9":{"A":[16,33,35,7,46,9],"v":5,"g":1},"13":{"A":[18,8,3,5,78,31,47],"v":6,"g":1},"15":{"A":[48,9,35,37,14,18],"v":5,"g":1},"23":{"A":[112,1,3,7,78,94,14],"v":6,"g":1},"25":{"A":[50,8,3,5,78,94,15],"v":6,"g":1},"27":{"A":[96,9,67,69,79,94,2],"v":6,"g":1},"31":{"A":[100,17,66,71,77,94,2],"v":6,"g":1},"33":{"A":[130,32,131,151,167,205,159,2],"v":7,"g":1},"37":{"A":[40,17,3,6,13,94,31],"v":6,"g":1},"41":{"A":[130,4,161,151,199,155,175,2],"v":7,"g":1},"45":{"A":[8,133,137,226,143,151,183,1],"v":7,"g":1},"53":{"A":[2,4,9,387,271,287,319,375,7],"v":8,"g":1}},"15":{"1":{"A":[64,1,67,7,79,31,42],"v":6,"g":1},"3":{"A":[36,33,34,7,15,24],"v":5,"g":1},"5":{"A":[72,1,3,6,79,31,46],"v":6,"g":1},"9":{"A":[80,1,3,7,14,31,62],"v":6,"g":1},"11":{"A":[24,33,35,38,14,17],"v":5,"g":1},"13":{"A":[18,40,35,37,14,17],"v":5,"g":1},"15":{"A":[36,1,2,71,15,94,23],"v":6,"g":1},"17":{"A":[96,1,3,7,15,94,30],"v":6,"g":1},"19":{"A":[104,1,67,6,79,94,10],"v":6,"g":1},"23":{"A":[112,65,3,71,78,94,4],"v":6,"g":1},"25":{"A":[114,72,3,69,78,94,4],"v":6,"g":1},"27":{"A":[96,9,3,5,79,94,14],"v":6,"g":1},"29":{"A":[114,80,67,71,12,94,16],"v":6,"g":1},"31":{"A":[2,16,139,19,197,159,175,11],"v":7,"g":1},"33":{"A":[2,32,3,151,167,77,159,39],"v":7,"g":1},"35":{"A":[2,132,161,151,167,203,159,1],"v":7,"g":1},"39":{"A":[130,32,139,163,143,213,159,2],"v":7,"g":1},"43":{"A":[130,8,139,177,167,199,159,2],"v":7,"g":1},"45":{"A":[130,4,193,151,167,143,187,2],"v":7,"g":1},"49":{"A":[4,133,176,135,171,203,159,1],"v":7,"g":1},"51":{"A":[2,192,131,151,167,143,189,1],"v":7,"g":1}},"16":{"1":{"A":[64,65,67,71,79,31,32],"v":6,"g":1},"3":{"A":[4,1,66,71,15,31,51],"v":6,"g":1},"5":{"A":[40,33,35,38,15,16],"v":5,"g":1},"9":{"A":[48,33,35,7,14,24],"v":5,"g":1},"11":{"A":[56,33,3,38,14,20],"v":5,"g":1},"13":{"A":[50,40,3,37,14,20],"v":5,"g":1},"17":{"A":[96,1,67,71,79,30,34],"v":6,"g":1},"19":{"A":[104,65,67,6,79,94,8],"v":6,"g":1},"23":{"A":[34,8,67,5,79,94,11],"v":6,"g":1},"27":{"A":[2,4,145,7,203,159,175,11],"v":7,"g":1},"33":{"A":[120,17,3,6,12,94,30],"v":6,"g":1},"37":{"A":[32,81,67,71,77,94,1],"v":6,"g":1},"39":{"A":[2,160,139,163,143,213,159,1],"v":7,"g":1},"41":{"A":[2,4,33,23,71,27,175,63],"v":7,"g":1},"45":{"A":[2,8,35,37,15,83,159,63],"v":7,"g":1},"47":{"A":[4,5,96,7,15,27,187,63],"v":7,"g":1},"51":{"A":[2,32,11,19,39,77,159,63],"v":7,"g":1},"53":{"A":[2,4,9,19,391,287,319,367,15],"v":8,"g":1}},"17":{"9":{"A":[52,33,34,7,14,24],"v":5,"g":1},"11":{"A":[56,33,35,6,14,24],"v":5,"g":1},"15":{"A":[100,1,66,7,79,94,10],"v":6,"g":1},"17":{"A":[32,65,3,71,79,94,5],"v":6,"g":1},"19":{"A":[104,1,3,6,79,30,46],"v":6,"g":1},"23":{"A":[98,72,3,5,79,94,12],"v":6,"g":1},"25":{"A":[114,8,3,69,78,94,6],"v":6,"g":1},"27":{"A":[130,132,65,135,143,159,187,4],"v":7,"g":1},"31":{"A":[36,17,2,7,77,30,47],"v":6,"g":1},"33":{"A":[112,9,67,69,78,94,2],"v":6,"g":1},"37":{"A":[2,136,139,225,143,151,183,1],"v":7,"g":1},"39":{"A":[2,32,11,35,143,85,159,47],"v":7,"g":1},"43":{"A":[2,8,11,49,39,71,159,63],"v":7,"g":1},"45":{"A":[130,8,163,165,143,211,159,2],"v":7,"g":1},"49":{"A":[2,8,35,69,15,27,183,63],"v":7,"g":1},"51":{"A":[2,4,9,35,15,151,319,351,63],"v":8,"g":1},"53":{"A":[2,4,9,275,391,287,319,367,7],"v":8,"g":1},"59":{"A":[2,4,33,279,295,395,319,351,7],"v":8,"g":1},"65":{"A":[2,384,259,263,271,287,319,381,1],"v":8,"g":1}},"18":{"1":{"A":[64,65,3,7,79,31,44],"v":6,"g":1},"5":{"A":[8,1,67,70,79,31,35],"v":6,"g":1},"9":{"A":[46,72,66,68,79,94,1],"v":6,"g":1},"13":{"A":[18,8,3,69,14,31,55],"v":6,"g":1},"15":{"A":[36,1,66,7,79,94,11],"v":6,"g":1},"17":{"A":[38,8,66,69,79,94,3],"v":6,"g":1},"19":{"A":[40,1,3,70,79,30,39],"v":6,"g":1},"23":{"A":[48,1,3,71,14,94,23],"v":6,"g":1},"25":{"A":[50,8,3,5,78,30,47],"v":6,"g":1},"29":{"A":[114,80,3,71,76,94,4],"v":6,"g":1},"31":{"A":[100,17,2,7,13,94,30],"v":6,"g":1},"33":{"A":[48,73,67,69,78,94,1],"v":6,"g":1},"35":{"A":[2,4,33,151,39,203,159,23],"v":7,"g":1},"37":{"A":[96,17,67,71,77,94,2],"v":6,"g":1},"39":{"A":[50,40,35,5,46,8],"v":5,"g":3},"41":{"A":[2,132,161,151,199,155,175,1],"v":7,"g":1},"43":{"A":[2,8,139,49,167,199,159,11],"v":7,"g":1},"45":{"A":[2,4,65,151,167,143,187,7],"v":7,"g":1},"49":{"A":[130,8,147,165,171,199,159,2],"v":7,"g":1},"51":{"A":[258,4,265,291,271,407,319,351,2],"v":8,"g":1},"53":{"A":[4,9,10,97,15,23,183,63],"v":7,"g":1},"55":{"A":[4,133,168,147,167,203,159,1],"v":7,"g":1},"57":{"A":[2,4,9,275,295,399,319,351,7],"v":8,"g":1},"59":{"A":[4,133,200,163,143,151,187,1],"v":7,"g":1},"61":{"A":[2,64,3,7,47,79,157,319,127],"v":8,"g":1}},"19":{"1":{"A":[64,65,67,7,79,31,40],"v":6,"g":1},"3":{"A":[4,65,66,71,79,31,33],"v":6,"g":1},"15":{"A":[100,65,66,7,79,94,8],"v":6,"g":1},"19":{"A":[40,65,3,70,79,94,5],"v":6,"g":1},"23":{"A":[98,8,3,5,79,30,46],"v":6,"g":1},"25":{"A":[130,136,131,69,143,159,183,8],"v":7,"g":1},"27":{"A":[96,9,3,69,79,94,6],"v":6,"g":1},"29":{"A":[116,17,2,7,76,94,14],"v":6,"g":1},"31":{"A":[36,17,2,71,13,30,55],"v":6,"g":1},"33":{"A":[34,80,67,71,77,94,1],"v":6,"g":1},"35":{"A":[130,132,33,151,167,203,159,4],"v":7,"g":1},"37":{"A":[104,81,3,70,77,94,4],"v":6,"g":1},"41":{"A":[2,32,3,23,199,29,175,47],"v":7,"g":1},"43":{"A":[2,136,139,177,167,199,159,1],"v":7,"g":1},"45":{"A":[2,8,163,37,143,211,159,11],"v":7,"g":1},"49":{"A":[2,264,259,277,391,287,319,367,1],"v":8,"g":1},"51":{"A":[2,8,35,21,39,75,159,63],"v":7,"g":1},"53":{"A":[130,8,195,165,143,151,187,2],"v":7,"g":1},"55":{"A":[4,5,40,19,39,75,159,63],"v":7,"g":1},"57":{"A":[258,4,321,263,303,335,411,319,2],"v":8,"g":1},"59":{"A":[4,133,168,195,143,155,183,1],"v":7,"g":1},"61":{"A":[2,320,259,263,303,335,413,319,1],"v":8,"g":1},"69":{"A":[2,64,3,23,71,31,173,319,127],"v":8,"g":1}},"20":{"3":{"A":[4,65,66,7,79,31,41],"v":6,"g":1},"5":{"A":[72,1,3,70,79,31,38],"v":6,"g":1},"9":{"A":[80,1,3,7,78,31,46],"v":6,"g":1},"11":{"A":[24,1,67,6,14,31,59],"v":6,"g":1},"15":{"A":[36,65,2,7,79,94,13],"v":6,"g":1},"17":{"A":[38,72,66,5,79,94,9],"v":6,"g":1},"19":{"A":[40,1,3,70,15,94,23],"v":6,"g":1},"25":{"A":[50,72,67,69,78,94,1],"v":6,"g":1},"29":{"A":[114,16,3,71,76,94,6],"v":6,"g":1},"31":{"A":[36,81,66,71,77,94,1],"v":6,"g":1},"33":{"A":[98,80,67,71,13,94,16],"v":6,"g":1},"37":{"A":[96,81,3,71,77,94,4],"v":6,"g":1},"39":{"A":[2,32,139,35,143,213,159,11],"v":7,"g":1},"41":{"A":[2,4,33,151,199,27,175,39],"v":7,"g":1},"43":{"A":[2,8,11,49,39,199,159,31],"v":7,"g":1},"45":{"A":[2,260,273,263,395,287,319,367,1],"v":8,"g":1},"47":{"A":[4,5,224,135,143,155,187,3],"v":7,"g":1},"49":{"A":[4,5,48,7,43,75,159,63],"v":7,"g":1},"51":{"A":[2,136,163,149,167,203,159,1],"v":7,"g":1},"53":{"A":[2,4,9,19,135,31,319,111,191],"v":8,"g":1},"55":{"A":[2,160,139,147,199,157,175,1],"v":7,"g":1},"57":{"A":[258,4,265,275,295,399,319,351,2],"v":8,"g":1},"59":{"A":[4,133,168,147,199,155,175,1],"v":7,"g":1},"63":{"A":[2,16,3,23,197,31,47,367,127],"v":8,"g":1},"65":{"A":[2,4,9,323,303,335,407,319,7],"v":8,"g":1},"71":{"A":[2,4,17,279,451,287,303,367,7],"v":8,"g":1}}}
```

## 5. Archive bridges

- [March S2 increment gaps](https://github.com/eliottcassidy2000/math/commit/9028ee068f623762eb330b8782dcbac4f94f3d70506478) uses labelled one-vertex additions to detect missing increments, but small-order controls alone did not certify all-order exhaustion. The marked parent enumeration above is justified by an independent logarithmic strong-order cutoff.
- [Weighted one-apex odd-cycle cut](https://github.com/eliottcassidy2000/math/commit/cc617a5c12b0ac8c3b9534c76ca9b2491cb86e69) gives a nonnegative directed-cut interpretation. Our split-endpoint formula supplies economical all-mask computation using two subset DP tables and the constrained min-cut optimization.
- [Corrected endpoint chain Smith block](https://github.com/eliottcassidy2000/math/commit/b988932f19e129b156829d04c03b31f8d3be7f94) emphasizes preservation of actual insertion paths, not accidental old adjacencies; our tensor counts the literal two path segments with every original arc intact.
- Cauchy's S214 and S197 provide the all-order cutoff and actual prior table. The peer #142 matching oracle similarly reduces a marked local optimization to a tractable combinatorial solver, but the outer choice of parents remains unrestricted in both settings.

Next: k=21 admits strong order10; extend the same parent algorithm with a complete order-nine representative file or independently enumerate only small-H parent classes. No claim about existence of all nonforbidden Hamilton path counts.
