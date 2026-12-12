# The comparison schedule has two independent dyadic time banks

Extend the [height-six comparison mask](gilbreath_gap18_height_six_second_bit_comparison_mask_20261212.md). Let r be the flat row, d=r+1 and Q the least power of two at least d (128 for rows 92 and 93). Write T=Qm+s, 0≤s<Q, and w(n)=2^popcount(n) for n≥0, with w(−1)=0. Define two sums of 0/1 linear flags depending only on r,s:

* X_s: for 2≤k≤r with k≤s+1, sum flags Delta^k S^i for shifts i that are bit-submasks of s+1−k.
* Y_s: for 2≤k≤r with k>s+1, sum flags Delta^k S^i for shifts i that are bit-submasks of Q+s+1−k.

On one phase, the enabled comparison count is exactly

    N(Qm+s) = w(m) X_s + w(m−1) Y_s.

The two banks are independent for a uniform phase. This gives the full schedule law by a convolution and applies to all higher moments. It is about which comparisons are activated, not their unsigned outcomes.

## Proof

The raw submask bound is T+1−k. Splitting it into its base-Q high and low parts gives m above for the first bank; in the second bank a borrow reduces it to m−1. The low parts are exactly the two bounds in the definitions. Every choice of high bits yields the same flag since S^Q=1 on the phase. The multiplicities are therefore precisely w(m),w(m−1); when m=0 a missing borrow bank has zero weight.

In the phase dual F_2[Delta]/(Delta^d), substitute S=1+Delta. For the first bank, i≤s+1−k, so the degrees used by Delta^k(1+Delta)^i are ≤s+1. In the second bank the degrees are all >s+1. These are functions of disjoint independent coordinates on the uniform phase, proving independence. This works for every phase residue, including empty banks. The i=0 flags show that each bank spans its full degree interval between 2 and r.

## Consequences and example

At fixed s, the joint covariance matrix for schedule counts across m has rank at most two. If both banks are present and m=1,2 are included, the rank is exactly two: the rows (2,1),(2,2) recover both bank values. For m≥1 the weight ratio is w(m−1)/w(m)=2^(v_2(m)−1), so it depends only on the trailing zeros of the block index. If the borrow bank is nonempty and that valuation grows, dividing by w(m−1) gives mean-square convergence to Y_s. This is not an assertion about comparison outcomes or actual prime gaps.

For r=92 and s=7, X has 19 flags with mean 9.5 and variance 4.75, while Y has 1,854 flags with mean 927 and variance 927.

| Depth | Coefficients on (X,Y) | Mean | Variance |
|---:|---|---:|---:|
| 135 | (2,1) | 946 | 946 |
| 263 | (2,2) | 1873 | 3727 |
| 519 | (2,4) | 3727 | 14851 |

The replay checks the full coefficient multisets by direct submask generation at 1,240 parameter triples and gives the exact example statistics.

```js
console.log((()=>{
const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}};
function banks(r,s){const d=r+1,Q=2**Math.ceil(Math.log2(d)), banks=[[],[]];
 for(let k=2;k<=r;k++){
   const hi=k>s+1, n=s+1-k+(hi?Q:0);
   if(n<0||n>=Q)throw Error("phase");
   for(const i of sub(n)){const f=sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n);banks[+hi].push(f);}
 }
 return banks;
}
function stats(A){const M=new Map();for(const x of A)M.set(x,(M.get(x)||0)+1);return [A.length,M.size,A.length/2,[...M.values()].reduce((n,x)=>n+x*x,0)/4];}
function hist(A,s){const H={};for(let j=0;j<2**s;j++){let N=0;for(const f of A){let p=0;for(let x=f&(BigInt(j)<<2n);x;x&=x-1n)p^=1;N+=p;}H[N]=(H[N]||0)+1;}return H;}

const collect=A=>{const M=new Map();for(const f of A)M.set(f,(M.get(f)||0)+1);return M;};
const w=x=>x<0?0:sub(x).length;
let checks=0;
for(let r=2;r<=17;r++){
 const Q=2**Math.ceil(Math.log2(r+1));
 for(let s=0;s<Q;s++)for(let m=0;m<=5;m++){
 const T=m*Q+s;if(T<r)continue;
 const A=[];
 for(let k=2;k<=r;k++)for(const i of sub(T+1-k))A.push(sub(i).filter(j=>k+j<=r).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n));
 const expected=new Map();for(const [j,bank] of banks(r,s).entries())for(const f of bank){const z=w(m-j);if(z)expected.set(f,(expected.get(f)||0)+z);
 const bound=(1n<<BigInt(s+2))-1n;if(j===0?(f&~bound)!==0n:(f&bound)!==0n)throw Error("independence split");}
 const actual=collect(A);if(actual.size!==expected.size||[...actual].some(([f,n])=>expected.get(f)!==n))throw Error("torus factor");
 checks++;
 }}
const r=92,s=7,[X,Y]=banks(r,s);return {checks,r,s,X:stats(X),Y:stats(Y),histX:hist(X,s)};
})());
```
