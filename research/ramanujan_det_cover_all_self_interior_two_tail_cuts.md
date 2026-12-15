# Two tail cuts solve an all-self split-line packing regime

The [all-mixed interior theorem](https://github.com/eliottcassidy2000/math/blob/39ac687cec7ea84c306ae1ec7569bc0df2abe9fe/research/determinant-cover-all-mixed-interior-tail-packing.md) gives three cuts with no self visits. Here is a complementary interior theorem allowing the **maximum** number of self visits: every line has six visits on X and six on Y. If some common nonzero type is stocked at least h times in each family, then two cuts and two parities give a complete test for h lines, with arbitrary sheet totals, not just a fixed-sheet boundary. This is a special closed form for the [general mask algorithm](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md).

Translate the three labels in both families by the common type to get labels 0,p,q, with p and q independent. This translation does not change any row XOR because each family occupies six slots. Let X_p,Y_p and X_q,Y_q be the nonzero-type stocks; the zero-type stocks X_0,Y_0 are at least h. Rename the sheets so that the two coordinate characters dual to p,q compare sheets (0,1) and (0,2) respectively. Write a_i for positive sheet totals. Then the conditions are exactly
```
|a_0−a_1| ≤ X_p+Y_p,    a_0+a_1 ≡ X_p+Y_p mod 2,
|a_0−a_2| ≤ X_q+Y_q,    a_0+a_2 ≡ X_q+Y_q mod 2.
```
Each a_i can be anywhere in [0,h]. There is no additional cut involving a_1−a_2: its apparent restriction follows from the two independent directions and their simultaneous realization.

## Proof

Necessity follows by counting the rows that disagree at a named pair of sheets: each needs at least one occurrence of the corresponding label in one of the two families. Their parity is the parity of the full stock in that label.

For sufficiency, choose nested positive tails of lengths a_0,a_1,a_2 on the h row slots. They have exactly D_p=|a_0−a_1| and D_q=|a_0−a_2| discrepancies. Reserve the p parities independently of the q parities as follows. In a single direction let X,Y be its stocks and D be the number of prescribed discrepancies. If D>0, reserve a single occurrence in every discrepancy row, with t assigned to the X family and D−t to Y. The allowed interval is
```
max(0,D−Y) ≤ t ≤ min(D,X),   t≡X mod 2.
```
If the left endpoint is D−Y it has the needed parity by the hypothesis; if it is zero and X is odd, then D and X are both positive so one works. If D=0 and both stocks are odd, reserve one occurrence in each family on the same row; if both are even nothing is needed. This gives exactly the desired XOR in that coordinate in every row. The two reservations are independent because they consume different label stocks. No prescribed row uses more than one copy of either nonzero label in a given family.

In each family add one copy of label zero on a row precisely if its two active reservations have odd total. At most h are needed, and the parity of the total spent in label zero matches its stock because the family length 6h is even. Each row now reserves either zero or two slots in each family. All residual stocks and residual per-family row capacities are even; fill them by identical pairs in each family independently. The prescribed nested deck words are then available. This is a positive construction, not subtraction in the [joint pairing lattice](https://github.com/eliottcassidy2000/math/blob/bce0077f3824897f04fb1161de459a80de9ae7f5/research/ramanujan_det_cover_joint_sheet_self_node_pairing_lattice.md).

The [marked Ferrers atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/9e8e7697b747c009cc1dfc57f89b088a2bc3daa1/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md) records why the named rows are kept: in this case the two directions can be physically filled independently only because a common large stock pays for the rowwise parity repair in both families. The next case is when the abundant labels differ, or when mixed visits enter, so this independent reservation argument no longer applies. The geometry supplies transported split-line test classes, not curves asserted effective on the pinned cover.

## Replay

Labels 1,2 in the script are the translated labels p,q. The direct recursion enumerates every admissible allocation and orientation at heights 1–3.

```js
function fast(X,Y,A,h){
 return [[0,1,1],[0,2,2]].every(([a,b,i])=>Math.abs(A[a]-A[b])<=X[i]+Y[i]&&((A[a]+A[b]+X[i]+Y[i])&1)===0);
}
function brute(X,Y,h){
 const W=Array.from({length:4},(_,j)=>[[0,j&1,j>>1&1],[1,1-(j&1),1-(j>>1&1)]]);
 function splits(r){let a=[];for(let j=0;j<=Math.min(r[1],6);j++)for(let k=0;k<=Math.min(r[2],6-j);k++)if(r[0]>=6-j-k)a.push([6-j-k,j,k]);return a;}
 let A=new Set;
 function go(x,y,i,c){if(i===h){A.add(c.join(","));return;}
 for(const a of splits(x))for(const b of splits(y)){
  let z=((a[1]+b[1])&1)+2*((a[2]+b[2])&1);
  for(let v of W[z])go(x.map((s,k)=>s-a[k]),y.map((s,k)=>s-b[k]),i+1,c.map((s,k)=>s+v[k]));
 }}
 go(X,Y,0,[0,0,0]);return A;
}
let seed=987,q=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%n;
let checks=0;
for(let h of [1,2,3])for(let t=0;t<80;t++){
 const make=()=>{let a=h+q(5*h+1),b=q(6*h-a+1);return [a,b,6*h-a-b];};
 const X=make(),Y=make(),got=brute(X,Y,h);
 for(let i=0;i<=h;i++)for(let j=0;j<=h;j++)for(let k=0;k<=h;k++){
  let A=[i,j,k];if(got.has(A.join(","))!==fast(X,Y,A,h))throw Error([X,Y,A,h]);checks++;
 }
}
console.log(checks); // 7920
```
