# One CRT circuit, radically different fibers: the closing gain and exact block repair

[Hadamard's precedence graph](https://github.com/eliottcassidy2000/math/commit/6578c4d4fc1e8a39d2625693242f3a813eb6b12d) detects whether a box is a perfect chart. It cannot say *how far* a failed chart is from perfect. Here a single marked arc weight varies the missing mass from almost zero to almost one, with the directed cycle and all proper block projections unchanged. The example also extends [Euler's repair count](https://github.com/eliottcassidy2000/math/commit/57164759c4052de0bbdddcfe8447d92cfc453792) to primitive **block** support, where the repair budget can be 27, not 3.

## Cycle and its closing read

Take r≥2 pairwise coprime lengths p₀=m < pᵢ (i>0), not necessarily prime. Let 0≤xᵢ<pᵢ. Take g a unit mod m. The output coordinates are y₀=x₀−g x₁ mod m, yᵢ=xᵢ−xᵢ₊₁ mod pᵢ for i>0, with xᵣ=x₀. CRT makes this a single linear digit chart on Z/M, M=∏pᵢ. The same directed cycle is retained for every g. Every projection omitting an entire block is uniform: fix the omitted digits, then solve the surviving equations backward along their disjoint paths, uniquely. If all lengths are prime this includes every proper-divisor projection. For a composite block do not assert uniformity on a quotient that merely reduces that block while retaining all blocks.

Set B=M/m and N=∏_{i>0}(pᵢ−m+1). There are exactly N outer output tuples (y₁,…,yᵣ₋₁) on which all solutions for x₀=t=0,…,m−1 are *integer translations* xᵢ=zᵢ+t. Indeed such a tuple is produced by z₀=0 and 0≤zᵢ≤pᵢ−m, and setting x₀=0 recovers z uniquely by backwards recurrence. On each of these N tuples the remaining read is

    y₀=(1−g)t−g z₁ mod m.

Write d=gcd(m,1−g). This slice has m/d attainable outputs with d inputs each; its binary input-output incidence matrix has field-independent rank m/d and every nonzero Smith factor 1 (disjoint unit incidences). For any of the other B−N tuples the fiber size is still at most m, and at most m−1 outputs are absent on the slice. Hence the fraction of holes H/M satisfies

    (N/B)(1−1/d) ≤ H/M ≤ (N/B)(1−1/d)+(1−N/B)(1−1/m).

It equals total variation from uniform because each output mass is a nonnegative integer multiple of 1/M. For fixed m and r, as the other lengths grow, the missing mass tends to 1−1/d. With g=1 it tends to 1−1/m, the maximal bound for any chart with fiber sizes at most m. With g=2 and odd m it tends to 0. Thus for large odd m and sufficiently large coprime outer lengths, the identical binary dependency table permits a nearly bijective chart and an almost entirely collapsed chart.

At m=27 the four gains 2,4,10,1 give no-carry ranks 27,9,3,1. This is the same image-index ladder as multiplication by powers of 3 on the marked [elliptic subgroup of order 27](https://github.com/eliottcassidy2000/math/commit/4856645a84e8ae972f9adb802b08cde938714842), and as the displacement reads in the cited *finite* Collatz cylinder. It does not identify the full Collatz orbit with the circuit. Like [the Fibonacci closing equation](https://github.com/eliottcassidy2000/math/commit/e4dc41869b9cf2dd794d7a18d60dff92b918cd9c), the underlying steps can be individually solved but the closing equation can lose information. The integer Smith factors of the Fibonacci operator and the ranks here are different invariants.

## Exact translation budget: the whole smallest block

Let f be the integer output multiplicity on the product, and let a nonempty multiset S of translations be a repair if the sum of the translated copies of f is constant. The Fourier transform of f is zero at each nontrivial character having at least one trivial block, by the uniform projections. It is **nonzero** at every character nontrivial in all blocks: the transform is the product of digit geometric sums. For each digit, the base of its geometric sum has a nontrivial component from the neighboring block because the coupling is a unit there. Since the lengths are coprime, its order cannot divide the digit's own length, so its geometric sum is nonzero.

Therefore the translation multiplicity must have zero Fourier projection onto the tensor of the zero-mean subspaces in all blocks. Equivalently, all its alternating 2×…×2 differences vanish: the tensor products of differences of two point masses span that space. If |S|<m, each block has an unused coordinate value. Take an occupied point and form the alternating cube with those unused values as opposite levels. The alternating sum is just the positive multiplicity of that point, impossible. The entire smallest axis at fixed other coordinates does repair, as translating along it averages over the missing block. At |S|=m every block except the smallest still has an unused value. Holding one occupied point's outer coordinates fixed and using those unused values in the same alternating test forces its multiplicity to be identical at all m first coordinates. So every optimal repair is a translate of the smallest axis. Under CRT it is one coset of the subgroup of order m.

For (3,5,7) the signed weights (55,56,99) mod 105 give 50 holes, 20 singleton, 20 double and 15 triple fibers. Hadamard's all-positive chart has 20 holes, 65 singleton and 20 double fibers; reflecting alternating digits and output signs gives the g=2 chart and leaves its histogram unchanged. The repair count is three for both. With m=27 and larger coprime lengths the exact translation budget is 27 despite 3 being the smallest prime. This is consistent with Euler's three-translation theorem: its stronger all-proper-divisors premise does not hold on this composite-block example.

## Direct replay

```js
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
function check(p,g){
 const m=p[0], M=p.reduce((a,b)=>a*b,1),B=M/m, f=new Uint32Array(M);
 const mod=(t,n)=>((t%n)+n)%n;
 for(let v=0;v<M;v++){
  let u=v, x=p.map(q=>{let t=u%q;u=Math.floor(u/q);return t;}), y=0;
  for(let i=p.length-1;i>=0;i--) y=y*p[i]+mod(x[i]-(i===0?g:1)*x[(i+1)%p.length],p[i]);
  f[y]++;
 }
 const hist=Array(m+1).fill(0);for(const t of f)hist[t]++;
 const N=p.slice(1).reduce((a,b)=>a*(b-m+1),1),d=gcd(1-g,m);
 const D=hist[0];if(D<N*(m-m/d)||D>N*(m-m/d)+(B-N)*(m-1))throw Error("hole bound");
 for(let j=0;j<p.length;j++){
  let s=Uint32Array.from({length:M/p[j]},()=>0),w=p.slice(0,j).reduce((a,b)=>a*b,1);
  for(let i=0;i<M;i++)s[(i%w)+w*Math.floor(i/(w*p[j]))]+=f[i];
  if(s.some(t=>t!==p[j]))throw Error("projection");
 }
 return hist;
}
if(check([3,5,7],2).join()!=="20,65,20,0")throw Error("105 original equivalent sign");
if(check([3,5,7],1).join()!=="50,20,20,15")throw Error("105 flipped");
for(const p of [[3,5,7],[3,7,11],[5,7,11],[7,11,13],[3,5,7,11],[9,11,13],[27,29,31,37],[27,101,103]]){
 for(let g=1;g<p[0];g++)if(gcd(g,p[0])===1)check(p,g);
}
```
