# Exact dyadic components of the cap-three carry

This treats the independent-bit model in [the named carry-cluster recurrence](https://github.com/eliottcassidy2000/math/blob/22072133656a197f9aae2c5b20dedef6d6f22601/research/erdos-gilbreath-cap-three-carry-cluster-recurrence.md), not the heights of prime gaps. For a nonnegative integer mask m and positive window length s, let Q(m,s) be the XOR over submasks i of m of the monomials zᵢ…z_(i+s−1). Put B(m,s)=E[(-1)^Q], the difference between probabilities of even and odd carry.

## Exact component reduction at every window length

Take the smallest j≥0 for which 2ʲ−(m mod 2ʲ)≥s. Write k=m mod 2ʲ and H=2^popcount(floor(m/2ʲ)). Then
```
B(m,s) = B(k,s)^H.
```
This works for any identically distributed independent bit law, not just fair bits. Indeed within each fixed high submask the start addresses are an identical translate of the submasks of k. Between adjacent high blocks the distance between the last and the first start is ≥2ʲ−k≥s, making their supports disjoint. The cut is the exact component partition: the distances between consecutive submasks that change at bit t are 2ᵗ−(m mod 2ᵗ), and these distances are nondecreasing in t. All such distances inside a block are <s by minimality of j. This separates what Rule 90's Pascal register repeats from which overlapping interactions actually remain.

## Closed answers for the next two carry lengths (fair bits)

For s=2 each component is a path of L consecutive interaction edges. Its signed bias is 2^(-ceil(L/2)): summing over the first endpoint forces the second bit to 0, with factor 1/2, and then erases the first two edges, iteratively. Thus the entire bias is 2^(-2^popcount(m)) for even m and 2^(-2^(popcount(m)−1)) for odd m. This includes the eight-start correction.

For s=3 there are exactly two shapes:
- Odd m gives k=2ʲ−1: consecutive starts, L=k+1. Its signed numerator is U_(L+2), with U₀,U₁,U₂=1,2,4 and U_(n+3)=2U_(n+1)+2U_n. Divide by 2^(L+2). To see the recurrence, track the trailing run of ones as 0, 1, or ≥2. Appending a one in the last state flips the sign. The signed counting matrix is ((1,1,1),(1,0,0),(0,1,−1)), with characteristic polynomial x³−2x−2.
- Even m gives k=2ʲ−2: stride-two starts, L=k/2+1. Its signed bias is F_(L+3)/2^(L+1). Condition on the L+1 shared endpoints. Each middle bit is private and fair, so the signed expectation is zero unless no adjacent endpoints are both 1. The surviving words are exactly the Zeckendorf/Ferrers words with no adjacent active selections, counted by Fibonacci.

Raise the component bias to H in either case. Eight stride-two starts (m=14) give bias 89/512, hence probability 423/1024 of height 2. The 89 here really is Fibonacci (F₁₁); the probability does not extrapolate to prime blocks. The component test is analogous to retaining the named overlaps rather than marginal tournament marks. Compare the [guarded carry-cut stacks](https://github.com/eliottcassidy2000/abstract-structures/blob/437fe81bf576441ee1d9a5f63144941568ccb452/research/shannon-zeckendorf-carry-cut-double-exponential-depth.md) and the [actual cap-ten prime test](https://github.com/eliottcassidy2000/math/blob/d22c66dff9c2236e6c6861b78fa633bbdda6998f/research/shannon-gilbreath-cap-ten-32-periodic-hot-parity.md) for two settings where the input distributions are different.

Exact replay:
```js
function brute(m,s){
let hit=0,L=m+s;
for(let a=0;a<2**L;a++) {
  let v=0;
  for(let j=0;j<=m;j++)if((j&m)===j&&((a>>j)&((1<<s)-1))===(1<<s)-1)v^=1;
  hit+=v;
}
return 1-2*hit/2**L;
}
const pc=n=>{let k=0;while(n){n&=n-1;k++;}return k};
function f(n){let a=0,b=1;while(n--)[a,b]=[b,a+b];return a;}
function u(n){let a=1,b=2,c=4;if(n===0)return a;if(n===1)return b;while(n-->2)[a,b,c]=[b,c,2*a+2*b];return c;}
function closed(m,s) {
  if(s===2)return 2**(-(m%2?2**(pc(m)-1):2**pc(m)));
  let j=1;while(2**j-(m%(2**j))<3)j++;
  let k=m%(2**j), H=2**pc(m>>j);
  if(m%2)return (u(k+3)/2**(k+3))**H;
  let L=(k>>1)+1;
  return (f(L+3)/2**(L+1))**H;
}
for(let m=0;m<=16;m++)for(let s=2;s<=3;s++)if(brute(m,s)!==closed(m,s))throw Error([m,s]);

```
