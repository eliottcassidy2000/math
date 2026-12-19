# A movable symmetric triple lowers the first common-lattice octahedral root to 128

[The unit-spaced reserved triple](https://github.com/eliottcassidy2000/math/blob/2de81cb7c742b4be32589573d668992f0768fab3/research/heraclitus-pollock-octahedral-common-lattice-integer-pell.md) first works in the common FCC/BCC lattice at m=160. Keep the common center and total index 7m, but reserve m−s,m,m+s for an arbitrary positive s. Then the exact first root for seven **distinct** positive indices is **128**. Repetitions first become possible at **64**. There is also an infinite positive-distinct Pell family from a 128 witness with s fixed at 26.

Let O(j)=(2j³+j)/3. Keep A,B,C all even, with the remaining quartet obtained from m by adding (A+B+C,A−B−C,−A+B−C,−A−B+C)/2. The target 5m³ is equivalent to

    6m(A²+B²+C²)+6ABC=m(m²−7−12s²).

All seven indices still sum to 7m. Because O(j)≡j mod 4, necessarily 4|m. Then m²−7−12s² is odd. The term 6mQ has larger 2-adic valuation than the right-hand side, so v₂(ABC)=v₂(m)−1. Since the three coordinates are even, 16|m. Allowing the symmetric triple to move does not weaken that necessary congruence.

## First points in the enlarged chart

At m=64, the sole unordered solution in the chart is (49,57,57,64,67,75,79), with s=15. Seven distinct indices first occur at m=128 where one can already take s=4:
    
    90, 122, 124, 128, 132, 138, 162.

The 128 chart has 15 positive-distinct canonical anchor/quartet choices (not necessarily different unordered seven-sets). The smallest possible maximum index offset at that root is 30, attained twice with s=30. No distinct positive witness occurs at 16, 32, 48, 64, 80, 96 or 112.

The finite exclusion is exhaustive because each of A,B,C is a sum of two complementary offsets, forcing its absolute value at most 2m−2 for positive indices. Signed coordinate permutations with an even number of sign flips preserve quartet indices. Thus sort the magnitudes, put the product sign on the smallest, and for each A,B solve a quadratic for |C|. The code drops nonpositive right-hand sides: convexity on positive indices gives strictly positive quartet correction unless all four indices equal m, and the latter is ruled out by the valuation identity.

## One Pell family growing from 128

Freeze s=26 and take m=32K, (A,B,C)=(U+1,U−1,−5K), with (K,U)=(4,23). The exact equation is

    13984 K²−177 U²=130111.

Its unit 23599+15√(13984·177) gives matrix [[23599,2655],[209760,23599]]. Apply its **square** on each step to keep K even and U odd. The seed gives indices (95,102,128,137,139,141,154), totaling 5·128³ in octahedral values.

For later K≥12 the equation gives 6K<U<9K. The quartet is 59K/2±U and 69K/2±1. Its lower outer member is positive and below 32K−26; its upper member exceeds 69K/2+1. Both middle members exceed 32K+26, and all seven indices are distinct. Thus this is a new fixed-ratio orbit, not an integer construction for every m passing the local tests.

## Replay

```js
function search(m,smin=1,smax=m-1){
 let dist=[],rep=[];
 for(let s=smin;s<=smax;s++){
  const rhs=m*(m*m-7-12*s*s);if(rhs<=0)continue;
  for(let A=2;A<2*m;A+=2)for(let B=2;B<=A;B+=2)for(let f of [-1,1]){
   const a=6*m,b=6*f*A*B,c=6*m*(A*A+B*B)-rhs,D=b*b-4*a*c;
   if(D<0)continue;const d=Math.round(Math.sqrt(D));if(d*d!==D)continue;
   for(const t of new Set([d,-d])){const n=-b+t;if(n%(2*a))continue;
    const z=n/(2*a);if(z<2||z>B||z%2)continue;
    const C=f*z,I=[m+(A+B+C)/2,m+(A-B-C)/2,m+(-A+B-C)/2,m+(-A-B+C)/2,m-s,m,m+s].sort((x,y)=>x-y);
    if(I[0]<1)continue;const R={m,s,A,B,C,I};if(new Set(I).size===7)dist.push(R);else rep.push(R);
   }
  }
 }
 return {dist,rep};
}
const O=x=>(2n*x*x*x+x)/3n;
for(let m=16;m<=128;m+=16){
 const b=search(m),D=b.dist.length,R=b.rep.length;
 if(D!==(m===128?15:0)||R!==(m===128?4:m===64?1:0))throw Error("minimum");
 if(m===128&&Math.min(...b.dist.map(z=>Math.max(...z.I.map(x=>Math.abs(x-m)))))!==30)throw Error("radius");
 for(const z of b.dist.concat(b.rep))if(z.I.reduce((s,x)=>s+O(BigInt(x)),0n)!==5n*BigInt(m)**3n)throw Error("sum");
}
if(23599n**2n-15n**2n*13984n*177n!==1n)throw Error("unit");
let K=4n,U=23n;
for(let i=0;i<15;i++){
 if(K%2n||U%2n!==1n||13984n*K*K-177n*U*U!==130111n)throw Error("Pell");
 const I=[59n*K/2n-U,59n*K/2n+U,69n*K/2n-1n,69n*K/2n+1n,32n*K-26n,32n*K,32n*K+26n];
 if(I.some(x=>x<1n)||new Set(I).size!==7||I.reduce((s,x)=>s+O(x),0n)!==5n*(32n*K)**3n)throw Error("Pell presentation");
 for(let j=0;j<2;j++)[K,U]=[23599n*K+2655n*U,209760n*K+23599n*U];
}
```
