# One extra signed row reduces the terminal high-bit audit from 5,354 to 3,203

The [four-bit terminal audit](https://github.com/eliottcassidy2000/math/blob/9f78a19bc1880235d2b1f06b3d08d2226d7f43da/research/gilbreath-prime2-four-bit-sparse-terminal-optimal-linear-audit.md) is optimal with independent ceilings. If the next row's named residues are already trusted, they remove **2,151** of the high-bit checks in the same true-prime replay through 19,999,999. The remaining **3,203** linear high-bit checks are optimal even allowing global adaptive XORs in this one-row-coupled model. If receipt queries are charged the same as high-bit queries and no receipts are preprovided, this is a trade, not a reduction in the total number of queries.

## One signed residue gives an order relation

Write a terminal cell as r_i+16q_i, with r_i in {0,1} and 0≤q_i≤c_i≤2. On a neighboring pair with different r, label the residues 0 and 1. The next absolute-difference cell has residue modulo 4 equal to 1 if q_0≤q_1, and 3 if q_0>q_1; equality is covered by the first case. At a same-residue pair it is always 0. Thus a trusted signed next-row receipt, at its true binary value, gives exactly q_0≤q_1 on that mixed edge. Knowledge modulo four suffices. These are actual receipts from the wider marked triangle; the method does not infer them from raw residues alone.

Keep a candidate c_i>0 if it is a residue-one cell, or if it is a residue-zero cell with no adjacent residue-one neighbor carrying the trusted receipt. Checking all these retained candidates suffices: every other positive-cap site is a residue-zero site bounded above by an audited residue-one site or a known-zero neighbor. A retained site can be audited with one linear bit: for cap one use the low bit of q, for cap two use XOR of the low two bits. At the prime endpoint all such reports are zero.

This is optimal in the stated model. Turn the retained q_i independently on or off in {0,1}, and put all other q_i at zero. All imposed inequalities hold, giving a full binary subcube of dimension equal to the retained count. Every global linear audit following the all-zero answer path must separate zero from every nonzero point of that subcube, so at least that many independent reads are necessary. When a receipt is not already available, each queried edge removes at most one candidate. Thus with s new receipt queries, at least 5,354−s further linear high-bit queries are required in this replay, even with adaptive query order: form the same subcube after fixing the entire all-zero path and its chosen edges. The lower bound is 5,354 total, attained by the receipt-free audit. This explains precisely what savings can and cannot be claimed.

## Same finite tape, new audit count

At depth 161 there are 1,270,444 cells and 5,354 positive caps. With the next row available, 386 residue-zero candidates have a residue-one neighbor of cap zero; another 1,765 have a positive-cap residue-one neighbor. The retained candidates consist of 768 residue-zero sites and 2,435 residue-one sites. No conclusion is asserted for still deeper receipts, physical constraints from earlier rows, or infinitely many primes. As in the [first-hit shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md), it matters whether extra marked observations are inputs or have to be purchased.

```js
function scan(B=20000000,U=161){
 const C=new Uint8Array(B+1),p=[];for(let i=2;i*i<=B;i++)if(!C[i])for(let j=i*i;j<=B;j+=i)C[j]=1;
 for(let i=3;i<=B;i+=2)if(!C[i])p.push(i);
 const g=Int16Array.from(p.slice(1),(x,i)=>(x-p[i])/2-1),f=g.slice();
 let first=null;
 for(let d=1,n=g.length-1;d<=U;d++,n--){
  for(let i=0;i<n;i++){let a=g[i],b=g[i+1],x=a-b,h=Math.abs(x),u;
   if((h&7)===0)u=Math.max(f[i]-(b&15),f[i+1]-(a&15));
   else if(x>=0)u=f[i]-(b&15);
   else u=f[i+1]-(a&15);
   f[i]=u;g[i]=h;
  }
  if(!first&&f[0]>1)first=[d,p[d+1],f[0],g[0]];
 }
 const N=g.length-U, C0=new Uint8Array(N),A=[0,0,0],max=[0,0],hist={},witness=[];
 for(let i=0;i<N;i++){if(g[i]>1||f[i]%16!==g[i])throw Error("row");C0[i]=(f[i]-g[i])/16;hist[f[i]]=(hist[f[i]]??0)+1;}
 for(let i=0;i<N;i++)if(C0[i]){
  const K=[i-1,i+1].filter(j=>j>=0&&j<N&&g[j]>g[i]);
  for(const k of K)if((Math.abs(g[i]-g[k])&3)!==1)throw Error('receipt');
  if(K.length){const j=K.reduce((a,b)=>C0[a]<=C0[b]?a:b);
    A[C0[j]?1:0]++;if(witness.length<5)witness.push([i,j,p[i]]);
  }else{max[g[i]]++;A[2]++;}
 }
 return {first,N,hist,A,max,witness,last:p.at(-1)};
}
const got=scan();
if(JSON.stringify(got)!=="{\"first\":null,\"N\":1270444,\"hist\":{\"0\":632297,\"1\":632793,\"16\":2914,\"17\":2431,\"32\":5,\"33\":4},\"A\":[386,1765,3203],\"max\":[768,2435],\"witness\":[[66657,66656,836747],[66659,66658,836753],[66661,66660,836789],[66662,66663,836807],[66664,66663,836833]],\"last\":19999999}")throw Error(JSON.stringify(got));
console.log(got);
```
