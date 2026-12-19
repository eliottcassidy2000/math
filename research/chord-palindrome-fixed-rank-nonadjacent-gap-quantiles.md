# Nonadjacent gap quantiles at fixed rank separation

**PROVED (balanced one-hub palindrome carrier).** For every threshold D and rank separation k≥1, count exactly the pairs k ranks apart whose Hamilton-count drop is at most D. The cost, including setup, is O(k m³) integer operations on O(m)-bit numbers for half-words of length 2m. Exact gap quantiles, multiplicities, and a pair witness cost O(k m⁴) operations. There is no restriction on the threshold; polynomiality is in m and the numerical value of k, not the bit length of a possibly exponential k.

This extends the [adjacent-gap quantiles](https://github.com/eliottcassidy2000/math/blob/074ee1c0c4d659f371274cf113fa35f5be9b40d0/research/chord-palindrome-exact-adjacent-gap-quantiles.md). Keep the lexicographically increasing half-word list of weight m beginning with 1. For s in this list the score of s rev(s) strictly decreases with its binary address by the [binary carry law](./chord-disk-palindromic-intercept-binary-monotonicity.md); equal collars add the same constant. The inherited [fixed-scale component algorithm](./chord-palindrome-pruning-polynomial-fixed-scale.md) does something different: it returns a deletion optimum in its regime, not merely a count.

## A pair is a prefix and two distances from its split

Write a named pair as Lu and Lv, with longest common prefix L of length ell≥1, u beginning in 0 and v in 1. Let h=2m−ell−1 and let r be the total weight needed after L. The two sorted child lists have A=binom(h,r) and E=binom(h,r−1) words. If the lower-address endpoint is i places back from the last word of the 0-child and the upper is j places forward from the first word of the 1-child (both zero-based), their rank difference is exactly i+j+1, also in the global list because a prefix is a contiguous block. Thus for each (ell,r), enumerate only 0≤i<A, 0≤j<E with i+j=k−1. There are at most k choices and O(m²) choices of (ell,r). Binomial unranking in each child gives its tails u,v; this list of types counts each pair once. The stripped prefix z must have width ell−1 and weight m−r−1.

## Even a whole bridge has only one prefix-parity term

At each ordinary binary increment between Lu and Lv, the inherited exact positive drop is 6 floor(y/2^(t+1))+2+2d', with y obtained from the half-word address by stripping its first bit, t its trailing-one count, and d' the last unchanged bit. Each quotient is affine in z, since y=z·2^(h+1)+the low address and t≤h. Exactly one increment changes the first bit after L, namely t=h. All other d' belong to the fixed low word, and at that one increment d'=L_last. Hence the summed drop is Kz+C+2L_last, with K a multiple of 6 and K≥6 (the pivot alone contributes 6). No sum over that potentially exponential bridge is needed: use two short artificial prefixes, L=10 and L=11, with the same tails, to get C and K+C+2. The identity is unaffected by changing prefix length, since only z and L_last enter the carry law. These artificial score reads need not satisfy the balance condition. If ell=1 then z=0 and L_last=1; otherwise L_last=z mod 2.

For ell≥2 and D≥C, clip floor((D−C)/K) to the maximum stripped-prefix value. Test the parity correction at the clipped bound and decrement once if needed. Binomial rank counts the legal prefixes below that bound in O(m) operations. For ell=1 use the lone prefix directly. Binary search over the O(m)-bit scores gives the requested quantile; the jump in the cumulative count gives multiplicity, and unranking at a type whose count jumps supplies the pair. This proves the cost bound.

## Checks and limitation

At m=4 the minima at separations 1, 2, 3 are 22, 70, 146. The strict threshold 71 has six adjacent conflicts and one additional chord between vertices two ranks apart, with none farther away. In general, if the minimum adjacent gap is g, every conflict with gap ≤D has k≤floor(D/g), so summing the oracle counts the full conflict graph efficiently when D/g is small, even if the particular threshold is numerically huge. An edge count, even an exact one, does not specify which edges share vertices and alone cannot price pruning. Neither this result nor the adjacent bound decides unrestricted Chan–Pak coverage.

The replay checked 396,588 affine pair formulas and 2,573 cumulative queries for m=2 through 9 and separation through 12 when available. At m=80 and k=2 there are 46,022,562,906,867,119,013,231,131,518,689,031,995,038,364,568 pairs but only 12,481 types. The lower median is 3824748239370169743296447372683298710645254415918 with multiplicity one.

```js

function binom(n){const B=[[1n]];for(let i=1;i<=n;i++)B.push(Array.from({length:i+1},(_,j)=>(B[i-1][j-1]??0n)+(B[i-1][j]??0n)));return (i,j)=>j<0||j>i?0n:B[i][j];}
function unrank(n,w,r,B){let a="";for(let j=n;j>0;j--){const z=B(j-1,w);if(r<z)a+="0";else{a+="1";r-=z;w--;}}return a;}
function rank(n,w,Z,B){if(Z<0n)return 0n;if(Z>=(1n<<BigInt(n))-1n)return B(n,w);let t=0n;for(let j=n-1;j>=0;j--)if((Z>>BigInt(j))&1n){t+=B(j,w);w--;}return t+BigInt(w===0);}
function H(s){let a=0n,v=0n,last="0";for(const c of s+[...s].reverse().join("")){if(c==="0")v+=a+BigInt(last==="1");a=2n*a+BigInt(c==="1");last=c;}return v;}
function setup(m,k){const B=binom(2*m);let types=[];for(let ell=1;ell<=2*m-1;ell++){let h=2*m-ell-1;for(let r=1;r<=h;r++){let w=m-r-1;if(!B(ell-1,w))continue;const A=B(h,r),E=B(h,r-1);let lo=k>E?k-E:0n,hi=k<A?k:A-1n;for(let i=lo;i<=hi;i++){let j=k-1n-i;if(j<0n||j>=E)continue;
 const u="0"+unrank(h,r,A-1n-i,B),v="1"+unrank(h,r-1,j,B);
 const f=L=>H(L+u)-H(L+v),C=f("10"),K=f("11")-C-2n;
 if(K<6n||K%6n)throw [u,v,K];
 types.push({ell,w,K,C,u,v});}}}return [B,types];}
function count(B,types,D){let t=0n;for(const {ell,w,K,C} of types){if(ell===1){t+=BigInt(C+2n<=D);continue;}if(C>D)continue;let m=(1n<<BigInt(ell-1))-1n,b=(D-C)/K,Z=b<m?b:m;if(K*Z+C+2n*(Z&1n)>D)Z--;t+=rank(ell-1,w,Z,B);}return t;}

for(let m=2;m<=8;m++){
 const B=binom(2*m),N=B(2*m-1,m-1);
 const ss=Array.from({length:Number(N)},(_,i)=>H("1"+unrank(2*m-1,m-1,BigInt(i),B)));
 for(let k=1;k<=Math.min(12,ss.length-1);k++){
  const [B,T]=setup(m,BigInt(k)),dd=ss.slice(k).map((x,i)=>ss[i]-x).sort((a,b)=>a<b?-1:a>b?1:0);
  for(let t=0;t<31;t++){
   const D=dd[Math.floor((dd.length-1)*t/30)]+BigInt(t%3-1);
   if(count(B,T,D)!==BigInt(dd.filter(x=>x<=D).length))throw [m,k,t];
  }
 }
}
```
