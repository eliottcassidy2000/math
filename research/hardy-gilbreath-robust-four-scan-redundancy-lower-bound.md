# Robust four-scan Gilbreath checks need redundant reads

The [sharp four-scan equivalence](https://github.com/eliottcassidy2000/math/blob/ef9c1fb8c9ef975a1b1ea5e01f8b24bc9c155ab9/research/hardy-gilbreath-sliding-cube-scan-sharp-periodicity.md) gives a minimum-size bank of P−4 independent parity checks. The [expander replacement](https://github.com/eliottcassidy2000/math/blob/437e3c84e0f738ec4f59ff8f08be1b3a93e09a0e/research/weil-gilbreath-robust-cube-kernel-row-expander-checks.md) spends extra checks to make the number of disagreements track the number of physical edits. That redundancy is necessary: **any** binary linear bank with bounded per-bit incidence and constant-factor repair soundness needs Ω(P) checks *beyond* P−4. It need not have a graph form.

## General relative-code bound

Let H be a binary matrix with m rows, rank r and column weights at most Δ. Let K=ker H and K₀ a proper subspace of K. Define the relative minimum weight d_rel=min{wt(z): z in K outside K₀}. Suppose every input x can be changed into K by at most C·wt(Hx) bit edits. Then
```
d_rel ≤ 1 + C Δ (m−r+1).
```
Choose r original rows forming a basis, without taking linear combinations. In the coordinates of those selected checks, for each unit syndrome choose a representative x_i of least Hamming weight. Its full syndrome has at most 1+(m−r) nonzero entries. Hence wt(x_i)≤C(1+m−r). For a physical unit input e_j, subtract the sum of the x_i corresponding to its failed basis checks. At most Δ of them appear, so the result has weight at most 1+CΔ(1+m−r). These corrected unit vectors span K: the correction is a linear map into K that restricts to the identity on K. Thus at least one corrected unit vector lies outside K₀. The bound does not assume that a minimum edit algorithm is linear; the linear map here is only a choice of representatives.

## Apply directly on raw half-gap bits

Let F(x)_i=x_i XOR x_(i+P) for 0≤i≤P+2. The four-scan kernel K is the inverse image under F of the eight-periodic tapes with even period word, and K₀=ker F. The map F is onto since the raw comparison graph consists of disjoint paths. Its target periodic subspace has dimension seven, so r=P−4. Any x in K outside K₀ has at least two ones in its period word. The first P edges of F are disjoint raw bit pairs and include P/8 full periods, so wt(x)≥P/4. Equality is achieved by putting period ones in two of columns 3 through 7 and repairing their isolated core pairs with one raw bit each. Thus a four-scan bank must satisfy
```
m ≥ P−5 + (P/4−1)/(C Δ).
```
Use the integer ceiling and m≥P−4. If m=P−4 exactly, then CΔ≥P/4−1. Since the raw tape length is 2P+3, this rules out constant distortion at bounded incidence for a minimum-size bank, even after arbitrary XOR recombination into new parity checks. In comparison with the [bounded-incidence and exact read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md), this makes the cost of robustness an explicit rank surplus, and the relative subspace prevents the harmless raw flips inside F's kernel from hiding it.

The simple minimum bank of rolling eight-bit parities exhibits the loss. A delayed tape equal to 0 before the midpoint and 1 after it fails exactly four rolling checks (the four odd split positions). Its exact raw edit distance is P/2: each of the eight lanes is balanced in the first P positions, and an even target with ones in columns 0,1,2,3 pays no extra cost at the overlaps. So its C is at least P/8. This uses the [midpoint obstruction](https://github.com/eliottcassidy2000/math/blob/62aad77818a9bb9eb8ed3073615f5d538f3727ab/research/gilbreath-four-cube-scan-no-uniform-hamming-stability.md) for a *different* bank, and the lower bound above says reordering or sparsifying the minimum basis cannot cure it uniformly.

## Replay

Checks 771 small connected graph repetition banks and the midpoint distance against all even period words at four widths. These are deterministic coding results, not prime distributions.

```js

let graphs=0;
for(let n=2;n<=5;n++){
 const all=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)all.push([i,j]);
 for(let m=1;m<2**all.length;m++){
  const E=all.filter((_,j)=>m>>j&1), deg=Array(n).fill(0);
  for(const [i,j] of E){deg[i]++;deg[j]++}
  let C=0, connected=true;
  for(let z=1;z<2**n-1;z++){
    let ones=0;for(let j=0;j<n;j++)ones+=z>>j&1;
    let fails=0;for(const [i,j] of E)fails+=((z>>i)^(z>>j))&1;
    if(!fails){connected=false;break}
    C=Math.max(C,Math.min(ones,n-ones)/fails);
  }
  if(!connected)continue;
  if(1+C*Math.max(...deg)*(E.length-n+2)<n-1e-10)throw Error('tradeoff');
  graphs++;
 }
}
const table=[];
for(const P of [16,32,256,8192]){
 const t=Uint8Array.from({length:P+3},(_,i)=>+(i>=P/2));
 let failures=0;
 for(let i=0;i+8<=t.length;i++){
  let y=0;for(let k=0;k<8;k++)y^=t[i+k];failures+=y;
 }
 let D=Infinity;
 for(let w=0;w<256;w++){
  let parity=0;for(let j=0;j<8;j++)parity^=(w>>j)&1;if(parity)continue;
  let z=0;for(let i=0;i<P;i++){
   const b=(w>>(i%8))&1;
   z+=(t[i]^b)|(i<3?(t[i+P]^b):0);
  }D=Math.min(D,z);
 }
 if(failures!==4||D!==P/2)throw Error('step');
 table.push({P,failures,D});
}

if(graphs!==771)throw Error('graph census');
console.log({graphs,table});
```
