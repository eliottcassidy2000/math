# A real prime-ending switch exposes an exact dyadic depth clock

**Unconditional and deterministic.** Work on the odd-prime half-gap tape, not on the iid cap-two model. A change of prime ending modulo 4 after L equal consecutive endings gives a diagonal of odd cells through the first L rows, and packs an exact depth clock beside it. For L=2^r, the r named offsets 1,2,4,…,L/2 recover the row depth parameter m in {1,…,L} when the prime suffix residues are given. Fewer than r binary reads cannot distinguish all L depths, even adaptively. If only contiguous prefixes are allowed, the exact required length is L/2+1. There are at least X^(14/15−η) distinct such switches through primes ≤X for all sufficiently large X, uniformly for 2≤L≤c_η log log log X (and for the simultaneous smaller depths at each individual switch).

## Local transport and optimal readout

Write c_i for the two mod-4 ending colors of consecutive odd primes. The parity of row d of normalized prime gaps is Δ^(d+1)c since the raw half-gap is odd precisely when the two endpoints have distinct endings. Put m=d+1. Suppose indices t−L,…,t−1 share a color and t is the first different color. Subtract the shared color and put B_i=c_(t+i)−c_(t−1) in F₂ for i≥0. Let R_m(i) be the half-gap row m−1 cell whose support ends at prime index t+i. The m predecessors include no unknown left-side marks: the last L colors before t were all zero after subtraction. Consequently
```
R_m(z) = (1+z)^m B(z),   B(0)=1.
```
Use this formula only for the displayed finite run and for offsets whose endpoint is present. In particular R_m(0)=1 for all 1≤m≤L. For different m,n in that range, the first different coefficient is at i=2^v₂(m−n): if n−m=2^j u with u odd, then (1+z)^(n−m)−1 starts at z^(2^j); multiplying by a unit with constant term 1 cannot affect that valuation. The largest such first difference is L/2, attained by depths a and a+L/2. This proves the optimal contiguous prefix length.

To read m sparsely at offset i=2^j, use its already recovered lower j binary digits. Lucas's theorem gives R_m(i) as the XOR of B_i, the unknown bit m_j, and B_(i−k) for nonzero k<i that are submasks of those known lower digits. The unknown bit multiplies B_0=1. This recovers the low r digits, hence m in {1,…,L}. No parity probabilities or magnitudes enter. One only needs the marked right endpoint and the raw suffix colors. This is complementary to [the stochastic clock](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8), the [one-cell packing](https://github.com/eliottcassidy2000/abstract-structures/commit/51e7c2870c1c5496ec664f3df341da970d017df8), and [support multiplicity between opposite long blocks](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50): this comparison reads marked depths after one switch, not the total Hamming weight between two blocks.

## Counting actual switches

Fix 0<η<1/4; larger η follows from a smaller one. Take H=ceil(X^(1/15+η/2)). [Maynard, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) supplies ≫X/(log X)^C starts of length-L consecutive 1 mod 4 strings starting by X/4, of diameter O(log X). The constant C can be taken independent of L in the stated range: with modulus 4 the extra denominator is 8^exp(O(L)), bounded by a fixed power of log X at L≤c log log log X. Group those starts in H-bins. A bin [b,b+H) is bad if (b+2H,b+4H] contains no 3 mod 4 prime. Its H succeeding test starts in [b+2H,b+3H) are all exceptional for the H-interval existence test. [Koukoulopoulos, Theorem 1.3](https://arxiv.org/pdf/1405.6592#page=3), with modulus limit 4 and its epsilon smaller than η/2, yields O_A(X/log^A X) such exceptional starts up to X/2. Different bins charge disjoint test starts, so the bad bins can discard at most O_A(X/log^A X) candidate starts. Any final partial bin costs O(H), negligible.

There are therefore ≫X/(H log^C X) occupied good bins. Retain the largest congruence class of their bin indices modulo 5. The intervals [b,b+4H] are disjoint. In each, the first 3 mod 4 prime after the monochromatic string is preceded immediately by at least L primes colored 1; select that prime as t. All selected switches are distinct. They lie below X/2 for large X, so the following L/2 primes are still ≤X by the prime number theorem. Taking the available suffix does not require those longer suffixes to be disjoint. Absorb the logarithm to obtain at least X^(14/15−η) marked clocks. This uses real consecutive primes and has no bearing on an iid model, a height cap, or the prime-3 apex.

## Literal replay

Odd primes up to one million. Checked 121,324 literal row cells and 53,612 depth decodes, with first switches at 13 (L=2), 229 (L=4), and 11,699 (L=8). No length-16 switch is required for this finite check.
```js
// Node.js: compare the binomial clock with literal absolute differences.
const X=1000000, composite=new Uint8Array(X+1),pr=[];
for(let v=2;v<=X;v++)if(!composite[v]){
 for(let u=v*v;u<=X;u+=v)composite[u]=1;
 if(v>2)pr.push(v);
}
const G=pr.slice(1).map((p,i)=>(p-pr[i])/2),examples=[];
let count=0, reads=0;
for(const L of [2,4,8,16]) {
 let run=1, hit=0;
 for(let j=1;j+L/2<pr.length;j++){
  if(pr[j]%4===pr[j-1]%4){run++;continue;}
  if(run>=L){
   hit++;
   if(hit===1)examples.push([L,pr[j-L],pr[j]]);
   const rows=[],B=pr.slice(j,j+L/2+1).map(p=>+(p%4!==pr[j-1]%4));
   let a=G.slice(j-L,j+L/2);
   for(let m=1;m<=L;m++){
    const row=a.slice(L-m,L-m+L/2+1).map(x=>x%2);
    rows.push(row);
    for(let i=0;i<row.length;i++){
     let z=0;
     for(let k=0;k<=i;k++)if((k&m)===k)z^=B[i-k];
     if(z!==row[i])throw Error("clock mismatch");
     count++;
    }
    let known=0;
    for(let b=1;b<L;b*=2){
     let bit=row[b]^B[b];
     for(let i=1;i<b;i++)if((i&known)===i)bit^=B[b-i];
     known|=b*bit;
    }
    if(known!==m%L)throw Error("readout mismatch");
    reads++;
    a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
   }
   for(let a=1;a<=L;a++)for(let b=a+1;b<=L;b++){
    const w=b-a,d=w&-w;
    if(rows[a-1].findIndex((v,i)=>v!==rows[b-1][i])!==d)throw Error("first difference");
   }
  }
  run=1;
 }
}
console.log({count,reads,examples});

```
