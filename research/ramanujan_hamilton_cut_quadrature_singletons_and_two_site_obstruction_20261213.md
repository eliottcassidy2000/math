# When cut switches can average Hamilton paths with half a bank

[Euler's full cut bank](https://github.com/eliottcassidy2000/abstract-structures/commit/fe8d5f5c65e935f0b4f46199acd44f290937a694) works path address by path address for arbitrary blocks. Drop the address and ask only for the exact **total average**, with the bank fixed in advance, universally over all input tournaments. The answer depends on whether the two ends of a block coincide.

**Results.** On seven singleton blocks **32 cuts** are necessary and sufficient, even with arbitrary positive weights, versus 64 for individual addresses. On nine singletons the sharp count is 128 rather than 256. For general blocks, however, the full 2^(n−1) bound remains necessary even for totals, already when each block is a transitive two-vertex tournament. These are exact amortized averages, not claims about attainable prime path counts.

## 1. Exact criterion in the singleton case

Represent a cut by signs x_i modulo their common negation. Put χ_B(x) = product of x_i over B; the cut characters are indexed by even subsets B. The [November boundary-degree theorem](https://github.com/eliottcassidy2000/math/blob/ee1bee7f251c31b3a71fa7a061aed876c4866524/05-knowledge/results/session250_sixteen_20261110/geometry/SWITCHING_BOUNDARY_RECURRENCE.md) says that the only possible nonconstant characters in the path count are those with 2 ≤ |B| ≤ 2 floor(n/3). More sharply every one of these characters occurs for some tournament.

For clarity, in a Hamilton word expand each edge indicator as (1 + s_ij x_i x_j)/2, where s_ji = −s_ij. A selected edge set is a union of disjoint paths. Reversing any odd-length selected component cancels it. Each remaining component contains at least three vertices and contributes its two endpoints to B. Conversely for every permissible B, pair its endpoints and use a distinct outside middle vertex for each pair. Their two-edge path forest contributes a nonzero coefficient to the corresponding monomial in the independent input edge signs. Precisely, with j pairs the coefficient up to sign is 2^j (n−2j)! / 2^(n−1), because the contracted forest can be placed in both directions for each component. Other edge monomials cannot cancel it as a function on the independent sign cube. This use of reversing components is close in spirit to [Grinberg and Stanley's proof of the Rédei–Berge expansion, equation 27](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf#page=44), but their odd-cycle symmetric function is not the same cut-average result.

Therefore a positive probability bank is exact for every tournament **iff** it annihilates every even nonempty cut character in that size range. Its total equals n!/2^(n−1). Equivalently, lift the bank antipodally to the full sign cube: it must be unbiased and (2 floor(n/3)+1)-wise independent, up to the ambient dimension. All low odd moments vanish automatically.

## 2. The sharp small cuts

| Singleton blocks | Full address bank | Least exact total bank |
|---:|---:|---:|
| 2 | 2 | 1 |
| 3 | 4 | 4 |
| 4 | 8 | 4 |
| 5 | 16 | 8 |
| 6 | 32 | 16 |
| 7 | 64 | 32 |
| 8 | 128 | 37–64 weighted; 48–64 uniform |
| 9 | 256 | 128 |

For 3 the required characters are all nonconstant ones. For 2, 4 and 6 there is just one allowed nonconstant density character, the full set, so a nonnegative normalized density has the form 1 + aχ_[n], |a|≤1. A single parity equation attains half the bank and nothing smaller can.

For 5, 7 and 9 the only allowed nonconstant density characters are B_i = [n] minus i. Their signs y_i = χ_Bi(x) range bijectively over the even-parity sign strings, because their only relation is product y_i = 1. The nonnegative normalized density is 1 + sum a_i y_i. If this density ever vanishes, it does so at the minimizers of the linear form over the parity slice. If z of the coefficients are zero and some coefficient is nonzero, each nonzero coordinate must individually minimize and the remaining parity leaves 2^(z−1) minimizers. If there are no zeros, the independently minimizing pattern either has correct parity, uniquely, or one must flip one minimum-magnitude coefficient, giving at most n minimizers. Thus at most half the cuts can have zero mass for n = 5, 7, 9. Equality in this half-bank bound requires exactly one nonzero coefficient of magnitude one: the unique form of extremizer is uniform on one side of a single B_i parity check.

For 8, a uniform parity slice of a size-six check gives 64. For a lower bound, fix any cut y, put u = (sum_i x_i y_i)^2, and use q(u) = (u−4)(u−16). It is nonnegative on all possible u = 0,4,16,36,64 and is 2880 at y. It has cut degree at most four. Its exact bank mean is its uniform mean 80, so each cut has mass at most 1/36. Equality with 36 cuts would force equal weights, but a uniform bank's antipodal lift has uniform margins on five sign coordinates and so its size must be divisible by 32. This is impossible at 36. It also implies that a uniform cut bank has size divisible by 16, giving the lower bound 48. No exact eight-singleton minimum is asserted.

## 3. The general-block lower bound, even for totals

Take each block as a_i → b_i, with its unique internal path. For i≠j the proposed connector b_i → a_j has an independent sign t_ij. Unlike the singleton case, t_ij and t_ji come from different physical edges. Choose one ordered spanning path on the block indices. In the total expansion, every monomial for a subset of the connector signs along that fixed path appears with a strictly positive coefficient whenever its cut-parity expectation is nonzero. Indeed every occurrence of that same ordered-edge subset has the same cut factor; there is no sign from reversing an arc. Thus all nonempty subset moments of the n−1 cut toggles on that fixed ordering must be zero. Their joint distribution is uniform on 2^(n−1) patterns, and a fixed spanning path reconstructs the original cut up to global sign. This rules out any smaller weighted cut bank. It even rules out smaller banks of arbitrary fixed edge-pair toggles via the same path marginal.

For a two-block example take a → b as one block and c as the other, with b → c → a. Both uninterrupted block orders work under the identity cut and neither works after the flip. This is where the singleton cancellation fails.

## 4. Odd cyclic totals do not need a closing mark

Euler's per-address XOR obstruction is real. But for an **unoriented cyclic ordering of singleton blocks** of odd length, reversing the address flips all required edge directions and hence flips the closing XOR. Exactly one of its two directed addresses is consistent, with one cut realizing it. The uniform cut mean of directed Hamilton cycles, counted up to rotation, is therefore (n−1)!/2^n for odd n ≥ 3.

Moreover, every exact singleton path bank above gives this same cycle mean. In a cyclic edge expansion any proper selected edge set is a path forest; odd selected components cancel by reversing their segments, exactly as before. The full selected cycle has empty cut boundary. So the same boundary-size constraint works for cycle totals as well. If n is even the full-cycle monomials survive reversal and the uniform cycle mean depends on the input tournament, although the smaller bank still matches it. This makes a precise difference between repairing one marked return and averaging all returns.

## Exact replay (JavaScript)
```js
const pow=n=>1<<n, verts=n=>Array.from({length:n},(_,j)=>j), pc=x=>{let c=0;for(;x;x&=x-1)c++;return c}, fact=n=>Array.from({length:n},(_,i)=>i+1).reduce((a,v)=>a*v,1);
const check=(x,s)=>{if(!x)throw Error(s)};
function H(R){
 const n=R.length,M=pow(n)-1,F=new Uint32Array((M+1)*n);for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let m=1;m<=M;m++)for(let x=m;x;x&=x-1){let i=31-Math.clz32(x&-x),v=F[m*n+i];if(!v)continue;for(let y=R[i]&~m;y;y&=y-1){let w=y&-y;F[(m|w)*n+31-Math.clz32(w)]+=v}}
 return F.slice(M*n).reduce((a,b)=>a+b,0);
}
function C(R){
 const n=R.length,M=(1<<n)-1,F=new Uint32Array((M+1)*n);F[n]=1;
 for(let m=1;m<=M;m+=2)for(let x=m;x;x&=x-1){let i=31-Math.clz32(x&-x),v=F[m*n+i];if(!v)continue;for(let y=R[i]&~m;y;y&=y-1){let w=y&-y;F[(m|w)*n+31-Math.clz32(w)]+=v}}
 return R.reduce((s,r,i)=>s+(r&1?F[M*n+i]:0),0);
}
const rows=(n,key)=>{const R=Array(n).fill(0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(key(k++))R[i]|=1<<j;else R[j]|=1<<i;return R;};
const flip=(R,s)=>R.map((r,i)=>r^((s>>i&1)?((pow(R.length)-1)^s):s));
const sw=(s,A)=>pc(s&A)%2?-1:1;
let seed=93619,checks=0,cycleChecks=0;
const rand=()=>{seed=Math.imul(seed,1664525)+1013904223|0;return seed>>>0;};
for(const [n,k] of [[2,2],[3,0],[4,4],[5,4],[6,6],[7,6],[9,8]]){
 const size=pow(n-1),cut=verts(size),M=pow(k)-1;
 const bank=cut.filter(s=>!k||sw(s,M)===1);
 for(let a=1;a<pow(n);a++)if(pc(a)%2===0&&pc(a)<=2*Math.floor(n/3))check(bank.reduce((s,x)=>s+sw(x,a),0)===0,'moment');
 const exhaustive=n<=5,bits=n*(n-1)/2;
 for(let t=0;t<(exhaustive?pow(bits):20);t++){
   const R=rows(n,j=>exhaustive?t>>j&1:rand()>>>31);
   const sum=bank.reduce((z,s)=>z+H(flip(R,s)),0);
   check(sum*size===fact(n)*bank.length,'averaging');checks++;
   if(n>=3&&n%2===1){check(bank.reduce((z,s)=>z+C(flip(R,s)),0)*pow(n)===fact(n-1)*bank.length,'odd-cycle averaging');cycleChecks++;}
 }
}
const y=[64,36,16,4,0],freq=[1,8,28,56,35],Q=u=>(u-4)*(u-16);
check(y.every(u=>Q(u)>=0)&&Q(64)===2880,'test polynomial');
check(y.reduce((s,u,i)=>s+freq[i]*Q(u),0)===128*80,'test mean');
console.log({exactAverages:checks,cycleChecks,eightPointBound:'at least 37 weighted, at least 48 uniform'});
```
