# Positive Ferrers read sums need more than the two parities

The [joint pairing lattice](https://github.com/eliottcassidy2000/math/blob/bce0077f3824897f04fb1161de459a80de9ae7f5/research/ramanujan_det_cover_joint_sheet_self_node_pairing_lattice.md) allows subtraction. Here ask for **positive sums of all-mixed split-line test classes** (no self-node visits). There is an exact packing test at every height h, and the lattice conditions plus the elementary positivity box are not sufficient. As in the source, the individual classes can be transported from different parameters; the statement is about positive sums of those transported tests, not simultaneous effective curves on the pinned surface.

Let M=(M_0,M_1,M_2,M_3) be the available mixed-node multiplicities, with labels 0,1,2,3 in the XOR group F₂² and sum 12h. Prescribe h sheet words w=(c₀,c₁,c₂). A word requests relative parity r=(c₀⊕c₁)+2(c₀⊕c₂). Let N_r count the rows requesting r. For each nonzero r, the odd-multiplicity labels in the corresponding row must be exactly one of the two pairs {0,r} and {1,2,3} minus {r}. For r=0, its odd-multiplicity labels are either empty or all four. This follows by classifying the even-cardinality subsets of four labels and taking their XOR.

**Exact test.** Choose x_r in 0…N_r for each r=1,2,3, the number using pair {0,r}; the others use its complementary pair. Subtract these reserved labels from M to get R. The desired words can occur exactly when a choice yields nonnegative R and either (i) R is all even, or (ii) R is all odd and N_0>0.

Necessity: the zero rows contribute the same parity at every label. Sufficiency: in case (ii) reserve one copy of each label in one zero row. Now all unused copies are pairs of identical labels. Every row has an even residual capacity (12 minus its reservation), and the sum of row capacities equals the supply. Place the pairs arbitrarily until all rows are full. The [all-mixed sign-orbit construction](https://github.com/eliottcassidy2000/math/blob/364861d6af534be0dbc11cd4bc86a926d9eb7c4d/research/eight-plane-determinant-cover-self-node-split-test-lines.md) realizes the selected label allocation, and the two deck lifts give precisely the requested word and its complement. If only the three total positive sheet counts are prescribed, enumerate nonnegative multiplicities of the eight words with those column sums and apply the same test. This is an exact finite test without enumerating 12-label rows at higher h.

**Strict obstruction with every node label present.** Take h=4, M=(45,1,1,1). The aggregate sheet counts (0,4,0) satisfy both relative parities and lie in the ordinary positivity box, but force four requests for r=1. At most two survive the pair budget: one pair {0,1} and one pair {2,3}. In the *same* mixed-node fiber (0,0,0) is realizable by reserving all four labels in one zero row and filling with identical pairs. Thus even after keeping the entire mixed-type histogram, one needs capacities for named component rows to turn an integral relation into a positive decomposition. This is a blocked positivity-box point, not a claim about nonnormality of the semigroup or its rational cone.

The Ferrers input is the [marked norm-fiber cube](https://github.com/eliottcassidy2000/math/blob/e6833eb5a56fb7526b04042c590b290a14e88163/research/eight-plane-zeckendorf-ferrers-splitting-line-cube.md). Its independent switches govern one norm fiber, while the new pair reserves govern how several rows can share one fixed stock. The distinction mirrors [physical midpoint collisions](https://github.com/eliottcassidy2000/math/blob/c6294d01b1db397dcb12134e0b33d74b1dae7a4b/research/hoffman-singleton-unchanged-pins-neighborhood-arcs.md): pair totals can agree while named witnesses compete for a scarce slot. It also separates the [single-unit carry preserving budgets](https://github.com/eliottcassidy2000/math/blob/d9018656469e897ccfa26c73edc432478b40efb9/research/ramanujan_det_cover_split_line_exceptional_carry.md) from a positive simultaneous packing claim. Including self-node visits requires reserving labels separately within each branch and tracking their coupled per-line degree budget; that case is not asserted here.

Exact height-two cross-check against all unordered or ordered pairs of actual one-line readouts: 78,975 candidate aggregate rows, 19,341 attainable. The two height-four examples are also checked.

```js
console.log((()=>{

const comps=(n)=>{let z=[];for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)for(let c=0;c<=n-a-b;c++)z.push([a,b,c,n-a-b-c]);return z;};
const bits=(w)=>[w&1,(w>>1)&1,(w>>2)&1];
const xor=([a,b,c,d])=> (b%2) ^ (2*(c%2)) ^ (3*(d%2));
const rel=([a,b,c])=>(a^b)+2*(a^c);
const sum=(v,w)=>v.map((x,i)=>x+w[i]);
const W=Array.from({length:8},(_,w)=>bits(w));
function possible(M,wr){
 let N=[0,0,0,0];for(const w of wr) N[rel(w)]++;
 for(let x=0;x<=N[1];x++)for(let y=0;y<=N[2];y++)for(let z=0;z<=N[3];z++){
  const a=N[1]-x,b=N[2]-y,c=N[3]-z;
  const R=[M[0]-x-y-z,M[1]-x-b-c,M[2]-a-y-c,M[3]-a-b-z];
  if(R.some(t=>t<0))continue;
  if(R.every(t=>t%2===0)||N[0]>0&&R.every(t=>t%2===1))return true;
 }
 return false;
}
const lines=comps(12).flatMap(M=>W.filter(w=>xor(M)===rel(w)).map(w=>({M,w})));
const actual=new Set;for(const a of lines)for(const b of lines)actual.add(sum(a.M,b.M).join(",")+";"+sum(a.w,b.w).join(","));
let tests=0,hits=0;
for(const M of comps(24))for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const target=[a,b,c], found=W.some(w=>{let v=target.map((n,j)=>n-w[j]);return v.every(x=>x===0||x===1)&&possible(M,[w,v]);});
 const key=M.join(",")+";"+target.join(",");if(found!==actual.has(key))throw [M,target];tests++;hits+=+found;
}
return {tests,hits,actual:actual.size,hard:possible([45,1,1,1],Array(4).fill([0,1,0])),easy:possible([45,1,1,1],Array(4).fill([0,0,0]))};
})());
```
