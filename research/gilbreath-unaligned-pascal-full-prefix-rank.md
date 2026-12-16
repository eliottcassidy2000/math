# The unaligned inverse-Pascal rank of a complete input prefix

The [aligned window rule](https://github.com/eliottcassidy2000/math/blob/cd20ba0ba1c8126e573d8218f63f5f401d1d7648/research/gilbreath-inverse-pascal-aligned-window-cut-rank.md) handles arbitrary free columns. In the complementary situation where all inputs of indices 0,…,m−1 are free, there is an exact rank rule for **any** desired output indices I, not just aligned blocks. Indices here are binomial indices. The auxiliary column zero really is included; a collar imposing it as fixed is not in this full-prefix assertion.

Reduce I modulo the least power of two P≥m and discard repetitions, by Lucas. If m=P the rank is the number of retained residues: these are rows of an invertible Boolean zeta matrix. Otherwise put L=P/2 and k=m−L. Let U be the set of low labels i mod L occurring among the retained rows, and B those that occur on both high-bit sheets. Then
```
rank(m,I) = |U| + rank(k,B).
```
To prove it, write a row with low label u and high bit b as (Z_L(u), b Z_k(u)), where Z_j denotes the first j submask coefficients. For each low label choose one row as a pivot; their first blocks are independent because they are distinct full zeta rows. Every second row with the same low label can subtract its pivot, leaving precisely (0,Z_k(u)); these generate independently of the first pivots. This proves the recurrence and supplies actual row witnesses. It counts the pending binary register; the wheel position and visited-residue sets stay separate.

In particular for one consecutive output interval of length w the rank is min(m,w), at *any* starting offset. Indeed any m consecutive rows are a triangular translate of the first m rows by Vandermonde's identity (the column-change matrix is upper triangular with diagonal ones). The conclusion holds over the integers for those m rows as a unimodular determinant identity, hence over every residue field.

This does not replace the aligned-window rule for restricted free-column sets. It gives an exact additional case, including arbitrary missing output positions and unknown starting offset if the indices are supplied. It is a finite algebraic tool for the wall filter, not a prime-gap bound.

```js
function rankPrefix(m,I){
 if(!m||!I.length)return 0;
 const P=2**Math.ceil(Math.log2(m));
 I=[...new Set(I.map(x=>x%P))];
 if(m===P)return I.length;
 const L=P/2,U=new Set(I.map(x=>x%L)),B=I.filter(x=>x<L && I.includes(x+L));
 return U.size+rankPrefix(m-L,B);
}
function direct(m,I){
 const B=[];let n=0;
 for(const i of I){let x=0n;for(let j=0;j<m;j++)if((i&j)===j)x|=1n<<BigInt(j);
  for(let j=m-1;j>=0;j--)if(x>>BigInt(j)&1n){
   if(B[j]!==undefined)x^=B[j];else{B[j]=x;n++;break;}
  }
 }
 return n;
}
let tests=0;
for(let m=1;m<=38;m++)for(let a=0;a<48;a++)for(let w=1;w<=18;w++){
 const I=Array.from({length:w},(_,i)=>a+i).filter(i=>(i*w+a)%7<5);
 if(rankPrefix(m,I)!==direct(m,I))throw Error([m,a,w]);tests++;
}
if(tests!==32832)throw Error(tests);
```
