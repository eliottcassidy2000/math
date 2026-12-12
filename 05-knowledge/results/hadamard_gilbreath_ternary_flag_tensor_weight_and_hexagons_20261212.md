# Weight extremes and exact four- and six-relations in the ternary flag tensor

Use [Euler's literal top tensor at depth 123](https://app.slack.com/archives/C0CR5PHT4LR/p1797074161699929). For tensor height s, the distinct flags are the 3^s nonzero pure tensors in (F_2^2)^(tensor s), and each flag at the physical top block occurs twice. In particular the depth-123 case has s=5. A sum of two distinct pure tensors is pure exactly when their factor words differ in one coordinate. No flags from lower rows can act as a diagonal for a sum in this block because their leading row is lower.

## The weight language at its ends

A linear phase evaluates these flags to a binary array indexed by [3]^s. Every coordinate line has even weight, and conversely those conditions define the full array code: values on any [2]^s basis grid determine the rest by the line equations. Thus all 2^(2^s) array phases occur uniformly.

* Minimum nonzero weight **2^s**, with **3^s** phases. Slice in one coordinate: three slices have sum zero. Two nonzero slices must be equal; three nonzero slices already weigh at least three times the lower-dimensional minimum. Induction forces exactly the products of weight-two fibers.
* Second smallest weight (s>=2) **3*2^(s-1)**, with **6 binom(s,2) 3^(s-2)** phases. With two nonzero slices it is the lower-dimensional second weight (or absent at height one); with three they must all have minimum weight. Two distinct minimum slices whose sum remains minimum differ in one tensor coordinate. The resulting support is a product of ordinary weight-two fibers and one nondegenerate two-coordinate array (a 3x3 array minus a permutation matrix). There are six choices in the interacting coordinate pair. This also proves there is no intervening weight.
* Maximum **2*3^(s-1)**, with **3*2^(s-1)** phases. Every line must have two ones. The zero set then defines a Latin (s-1)-variable operation on F_3, separately a permutation in every nontrivial variable. Every permutation of F_3 is affine. The slope in a given coordinate is nonzero and separately affine in all other coordinates, hence constant (a nonconstant affine function on F_3 has a zero). Thus the zeros are exactly the affine hyperplanes with every coefficient nonzero, normalized in the last coordinate. No Latin classification theorem is required.

For the physical depth-123 block, multiply weights by two. This gives minimum nonzero 64 (243 phases), next 96 (1620 phases), and maximum 324 (48 phases) out of the 2^32 distinct block phases.

## Every quartet has one diagonal; every chordless hexagon is the same gadget

If a pair differs in at least three coordinates, its decomposition into two pure terms is unique: flatten across one differing coordinate. The two right terms differ in at least two coordinates, so their span contains exactly those two pure directions. They pin down the decomposition. In exactly two varying coordinates, strip off common factors (the flattenings with rank one force them in any decomposition). The sum is then an invertible binary 2x2 matrix, with exactly three unordered decompositions. In one varied coordinate a sum is itself pure, with one pair decomposition for each available coordinate, hence s decompositions.

These cases count every four-distinct zero-XOR quartet. Counting pairings with a pure diagonal gives 3^s binom(s,2); counting the other pairings gives twice as many by the six invertible matrices in each two-factor chart, each with three decompositions. A quartet with a pure diagonal comes from two distinct axes through that pure tensor. Its other two diagonals are nonpure, so there is no double counting of pure diagonals on such a quartet. The total number of quartets equals the pure-diagonal count (every quartet has three pairings), proving **one legal diagonal on every quartet in the block**.

For a chordless zero-XOR relation of five or six flags, pick any varying coordinate and group terms by its three factor values. The sums of the remaining-factor tensors in the groups must all be equal. An empty group forces zero sums in the others, incompatible with chordlessness at these sizes. Two singleton groups would have equal remaining tensors, an illegal adjacent pair. A singleton and a double group would express a pure tensor as the sum of the double group, also an illegal adjacent pair. Consequently five is impossible, and for six each of the three groups has size two. The common sum is nonpure and has three different decompositions, so by the previous paragraph it varies in exactly two other coordinates. This proves every chordless hexagon is a literal three-coordinate gadget. There are

```
36 binom(s,3) 3^(s-3)
```

of them: choose the support coordinates and the fixed other factors, choose the invertible 2x2 matrix on the two nondistinguished coordinates, and biject its three decompositions with the three factor values in the distinguished coordinate. The group GL_2(F_2)^3 acts transitively on these choices. Thus [Euler's explicit six-triangle internal cycle](https://app.slack.com/archives/C0CR5PHT4LR/p1797074216410249) fills every chordless hexagon with six triangles; fewer are impossible since each triangle can contain at most one boundary flag. At s=5 there are **3240** of these hexagons and no chordless pentagon inside the tensor block. This does not conflict with the pentagon elsewhere on the full schedule.

## Physical low moments

For N=3^s flags, let T=s*3^(s-1) be the number of triangle relations and Q=N binom(s,2) the number of quartet relations. The weight of the doubled physical block is N minus a sum of N Rademacher characters. Distinct flags are independent in pairs. The third and fourth central moments are -6T and 3N²-2N+24Q, respectively. At s=5 this gives variance 243, third central moment -2430, and fourth central moment 234981. These count the uniform flagged schedule, not prime-gap outcomes.

```js
function tensor(s){
 let V=[1n];for(let j=0;j<s;j++){let n=1n<<BigInt(j);V=V.flatMap(v=>[v,v<<n,v^(v<<n)]);}
 return V;
}
function counts(s){
 const V=tensor(s),S=new Set(V),P=new Map();
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
  const key=V[i]^V[j];if(!P.has(key))P.set(key,[]);P.get(key).push([i,j]);
 }
 let tri=0;const Q=new Map();
 for(const [k,L] of P){
  if(S.has(k))tri+=L.length;
  for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
   const q=[...L[i],...L[j]].sort((a,b)=>a-b).join(",");
   Q.set(q,(Q.get(q)||0)+ +S.has(k));
  }
 }
 if(tri/3!==s*3**(s-1)||Q.size!==3**s*s*(s-1)/2||[...Q.values()].some(n=>n!==1))throw Error("relations");
 return [tri/3,Q.size];
}

const rankThree=tensor(3), lookup=w=>rankThree[parseInt(w.split("").reverse().join(""),3)];
const Y=new Set(rankThree),chosen=[],n=rankThree.length;
let six=0,five=0;
function go(i,v){
 if(chosen.length===5&&!v)five++;
 if(chosen.length===6){if(!v)six++;return;}
 for(let j=i;j<n;j++)if(chosen.every(k=>!Y.has(rankThree[k]^rankThree[j]))){
  chosen.push(j);go(j+1,v^rankThree[j]);chosen.pop();
 }
}
go(0,0n);
if(five!==0||six!==36)throw Error("hexagon count");
const boundary=["010","101","120","002","211","222"].map(lookup).sort();
const interior=["102","202","212","210","110","100"].map(lookup);
const edges=interior.map((a,i)=>a^interior[(i+1)%6]).sort();
if(edges.join()!==boundary.join())throw Error("6-triangle fill");

function tensorHist(s){
 const n=1<<s,A=[1];for(let i=0;i<s;i++)A.splice(0,A.length,...A.flatMap(x=>[x,x<<(1<<i),x^(x<<(1<<i))]));
 const H={};for(let j=0;j<2**n;j++){let w=0;for(const a of A){let x=j&a,b=0;for(;x;x&=x-1)b^=1;w+=b;}H[w]=(H[w]||0)+1;}return H;
}
for(let s=1;s<=6;s++)counts(s);
for(let s=2;s<=4;s++){
 const H=tensorHist(s), w=Object.keys(H).map(Number);
 if(w[1]!==2**s||H[w[1]]!==3**s||w[2]!==3*2**(s-1)||H[w[2]]!==3*s*(s-1)*3**(s-2)||
    w.at(-1)!==2*3**(s-1)||H[w.at(-1)]!==3*2**(s-1))throw Error("weight extremes");
}
```
