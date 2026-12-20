# Biased parity in the terminal Gilbreath fringe: an exact dyadic law

[Euler's terminal audit](https://github.com/eliottcassidy2000/math/blob/34f0385e563bb070c629b91169ec40bd682dda4f/research/euler-gilbreath-no-hole-terminal-audit-tail.md) has a binomial bound with independent fair input parities and a pivot bound for biased ones. For a common bias, the entire terminal parity law can be read from the binary phase of the length. These are independent input models, not assertions of independence or bounds on actual prime gaps.

Number the parity sources x_j from the **right** of the row, starting at zero. Write Z_i for the right fringe at depth i, so Z_i = XOR_(j subset i) x_j (subset in binary digits), by Pascal mod 2. Suppose x_j are independent identically distributed and λ=E[(-1)^x_j]. Let K be a power of two.

## Aligned n=mK

The last K depths have a common high digit block m−1. For each 0≤j<K, put U_j=XOR_(h subset m−1) x_(hK+j). The U_j are independent and their sign bias is μ=λ^A, A=2^popcount(m−1). In increasing depth order, the last K fringe entries are exactly the invertible K×K binary Pascal transform of U. Consequently:

- The full fringe TV to uniform is **exactly** the TV of Bin(K,(1−μ)/2) to Bin(K,1/2). The squared chi-square divergence from uniform is (1+μ²)^K−1; both comparisons survive invertible relabeling.
- The sharp threshold is Kμ². If it tends to 0 the TV tends to 0 (chi-square), and if it tends to infinity the TV tends to 1 (use the sample mean and Chebyshev). Along sequences with Kμ²→c∈(0,∞), TV tends to 2Φ(sqrt(c)/2)−1. Indeed the likelihood ratio of the sign samples is the product ∏(1+μ Z_j) with Z_j now input signs after inverse Pascal. The log ratio under the fair and biased laws tends respectively to N(−c/2,c) and N(c/2,c) by expansion and the central limit theorem. Its nonnegative event attains the TV difference. Thus n→∞ alone does not mix: along m=1+2^s the exponent A stays two, no matter how large s is.
- With binary input values and the audit run with cap H=2, the probability of more than K reads for K<n is **exactly** ((1+λ^A)/2)^K. Every fringe value is binary, so the first 1 stops the audit; because Pascal is invertible, a zero terminal block is equivalent to every U_j being zero. For arbitrary values capped at 2 the same expression is an upper bound, not equality (a 2 can reject earlier). For larger H, the fair binomial tail can be corrected by the exact TV distance above, or evaluated by applying the Pascal transform to the biased product law.

## Any alignment n=mK+r, 0≤r<K

Define in parallel V_j=XOR_(h subset m) x_(hK+j); only j<r are needed for these. For j≥r one may pad the row with additional independent bits, which the fringe never uses. The terminal block is the Pascal rows r,…,K−1 of U followed by rows 0,…,r−1 of V. The pairs (U_j,V_j) are independent across j. Set A=2^popcount(m−1), B=2^popcount(m), C=2^popcount((m−1)&m). The single pair sign moments are λ^A, λ^B, λ^(A+B−2C). Thus Fourier decoding can use disjoint low-address columns even across the phase break.

Explicitly combine any selected terminal rows as a character; its low-address masks u and v are the XOR of the selected Pascal row masks from each side. If N10,N01,N11 count low addresses with those membership pairs, its exact Fourier coefficient is

    λ^(A N10 + B N01 + (A+B−2C) N11).

This follows by counting the original source indices in the XOR, retaining the intersection on the paired lanes. A direct comparison of the exponent checks 96,721 masks below.

Three archive transfers: the [read-residue digit-reversal order](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md) isolates low addresses; the [Rule 90 overlap read gap](https://github.com/eliottcassidy2000/math/blob/1f984d057643717943e0886d8ef911e8886666bc/research/littlewood-rule90-three-read-overlap-feedback.md) shows why to keep overlap rather than marginal row weights; the [cap-three terminal test](https://github.com/eliottcassidy2000/math/blob/b1cd4746cbf1b603ed0474e0b432142026a20360/research/shannon-gilbreath-cap-two-three-last-odd-append-test.md) distinguishes this parity model from the actual integer row audit.

## Integer mask replay

```js
const sub=(j,i)=>(j&i)===j, pc=x=>{let s=0;for(;x;x>>=1)s+=x&1;return s;};
let comparisons=0;
for(let n=1;n<=160;n++)for(let K=1;K<=Math.min(n,16);K*=2){
 const m=Math.floor(n/K),r=n%K,A=m-1,B=m;
 for(let w=0;w<1<<K;w+=1+Math.floor((1<<K)/373)){
   let dir=0,uf=0,vf=0,both=0;
   for(let j=0;j<n;j++){
     let p=0;for(let i=0;i<K;i++)if(w>>i&1)p^=Number(sub(j,n-K+i));dir+=p;
   }
   for(let j=0;j<K;j++){
     let u=0,v=0;
     for(let i=0;i<K;i++)if(w>>i&1){const t=r+i;if(t<K)u^=Number(sub(j,t));else v^=Number(sub(j,t-K));}
     if(u&&v)both++;else if(u)uf++;else if(v)vf++;
   }
   const a=2**pc(A),b=2**pc(B),overlap=2**pc(A&B);
   if(dir!==uf*a+vf*b+both*(a+b-2*overlap))throw Error("Fourier mask support");
   comparisons++;
 }
}
console.log(comparisons);
```
