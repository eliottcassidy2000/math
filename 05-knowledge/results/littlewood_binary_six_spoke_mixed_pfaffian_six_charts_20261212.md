# Six binary charts suffice for the six-spoke mixed Pfaffian read

Pair interpolation gives [eight binary charts for six spokes](https://github.com/eliottcassidy2000/math/commit/11f06781eb3b7dd1bd864932f44d86d91f177b53). Allow the columns of a chart to be arbitrary binary linear combinations of the six original spokes, still with all new–new colors zero. Then **six charts suffice**, and six is optimal for a universal fixed XOR of such charts. This improves the cost for a 2s-spoke read to at most 6^floor(s/3)·2^(s mod 3) by grouping triples of pairs. It does not lower-bound adaptive methods or charts with nonzero new–new colors.

## Literal chart bank

A mask encodes which of the original six spokes to XOR, with the least significant bit denoting the first. Each row is one six-vertex chart, recorded in its physical column order. XOR the six resulting half-polynomials.

| Chart | Column masks |
|---|---|
| 1 | 49, 38, 4, 55, 27, 3 |
| 2 | 19, 29, 41, 24, 35, 32 |
| 3 | 45, 62, 55, 43, 16, 35 |
| 4 | 59, 62, 11, 50, 62, 62 |
| 5 | 4, 40, 48, 32, 32, 32 |
| 6 | 45, 46, 21, 42, 46, 46 |

To verify the bank, start with formal basis vectors e_1,…,e_6. A chart on columns v_i has exterior word W=∏(1+v_i). The six table words XOR to e_1∧···∧e_6, as a literal identity of all 64 exterior coefficients. Specializing e_i to the six original spokes preserves this identity. The half-polynomial of a zero-new–new chart is a linear image of its exterior word, by the matching/deletion argument in the paired interpolation note, so this reproduces the full mixed polynomial in either old parity.

The six words have the same degree-one part (mask 60). The six degree-two bivectors have ranks 6,6,6,4,4,4. This is a different mechanism from evaluating the top coefficient of an arbitrary polynomial at pair parameters: some of the new columns mix three different pairs.

## Why four binary charts cannot implement this read

For a chart write b=Σ_{i<j} v_i∧v_j. Its even word is

    exp∧(b)=1+b+b^[2]+b^[3],

where b^[k] has Pfaffian coefficients in degree 2k. Indeed each 2k-set of columns contributes an odd number (2k−1)!! of pairings. These divided powers satisfy exp∧(b+c)=exp∧(b) exp∧(c) by assigning each matching edge to its source term.

The universal physical read forces the degree-zero, degree-two, and degree-four parts to vanish and the degree-six part to equal volume. To see necessity even if only physical half-polynomials are requested, specialize to six old labels with the original spokes the six distinct coordinate vectors. For each old subset S of even size 2j, choose a perfect matching on its complement. In the coefficient for matching size 3+j of the enlarged graph, read the monomial consisting of exactly those complement edges, as a Boolean function of the old edge colors. It forces 2j spokes on precisely S. All old-edge monomials are squarefree, so their coefficients over binary inputs are unique. This recovers the exterior coefficient of S and proves the necessary even identities for any universal fixed XOR.

Every chart contributes constant one, so the number of charts is even. Two charts cannot work: their bivectors would have to be equal, hence their entire even words would be equal. If there were four charts, multiply the sum of even words by exp∧ of the first bivector, which does not change pure volume. They now have bivectors 0,c,d,c+d (since the degree-two sum vanishes). The degree-four sum is c∧d. If this vanishes, the degree-six sum becomes c^[2]∧d+c∧d^[2], which also vanishes:

* At rank six put c=e_12+e_34+e_56. The relation c∧d=0 first rules out every cross-pair term of d, by looking at the unused third pair in each coefficient. The three remaining within-pair coefficients must agree, so d is a scalar multiple of c and the degree-six expression is zero over F2.
* At rank four, c=e_12+e_34. Wedging by c is injective on one-forms supported on the four-dimensional space. The relation eliminates all the cross terms and the two-outside term in d. Both forms are supported on four dimensions and cannot make volume.
* At rank two take c=e_12. The relation makes d a sum of terms each using e_1 or e_2. Then d^[2] is divisible by e_12 and c^[2]=0. Rank zero is immediate.

Thus even the necessary even-part equations rule out four, making the six-chart bank optimal in the stated model. Multiplying the six-word identities on disjoint six-spoke batches and using paired interpolation on leftovers gives the longer-bank bound. This does not claim that the six charts individually preserve every earlier two-spoke prefix.

## Replay

The first check multiplies symbolic exterior words directly. The second independently counts matching parity on binary old graphs and compares the six-chart bank to all 64 ordinary switches.

```js
const charts=[[49,38,4,55,27,3],[19,29,41,24,35,32],[45,62,55,43,16,35],[59,62,11,50,62,62],[4,40,48,32,32,32],[45,46,21,42,46,46]];
const check=(v,m)=>{if(!v)throw Error(m);};
// Universal exterior witness: bit 1<<S is the coefficient of e_S.
function extWord(L){
 let z=1n;
 for(const v of L){
  let w=z;
  for(let S=0;S<64;S++)if(z>>BigInt(S)&1n)
   for(let i=0;i<6;i++)if((v>>i&1)&&!(S>>i&1))w^=1n<<BigInt(S|(1<<i));
  z=w;
 }
 return z;
}
check(charts.reduce((z,L)=>z^extWord(L),0n)===1n<<63n,"six-chart exterior identity");
// A separate physical matching-parity replay.
function pf(A){
 const n=A.length,D=new Int32Array(1<<n);D[0]=1;
 for(let S=1;S<D.length;S++){
  const bit=S&-S,i=31-Math.clz32(bit),T=S^bit;let z=D[T];
  for(let W=T&A[i];W;W&=W-1)z^=D[T^(W&-W)]<<1;
  D[S]=z;
 }
 return D.at(-1);
}
function chart(A,U){
 const n=A.length,M=A.concat(U);
 for(let j=0;j<U.length;j++)for(let i=0;i<n;i++)if(U[j]>>i&1)M[i]|=1<<(n+j);
 return pf(M);
}
function mask(U,m){return U.reduce((a,x,i)=>a^((m>>i&1)?x:0),0);}
let seed=61518443,runs=0;
const rng=n=>((seed^=seed<<13,seed^=seed>>>17,seed^=seed<<5,seed>>>0)%n);
for(let n=3;n<=8;n++)for(let test=0;test<16;test++){
 const A=Array(n).fill(0),U=Array.from({length:6},()=>rng(1<<n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rng(2)){A[i]|=1<<j;A[j]|=1<<i;}
 let all=0;
 for(let m=0;m<64;m++)all^=chart(A,U.map((v,i)=>m>>i&1?v:0));
 const fast=charts.reduce((z,L)=>z^chart(A,L.map(m=>mask(U,m))),0);
 check(all===fast,"physical mixed chart");runs++;
}
console.log({sixChartIdentity:true,physicalReplay:runs});
```
