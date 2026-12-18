# One octahedral selector: the exact dyadic price and the sharp ternary height scale

This extends [Hardy's mod-four transfer](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md) and distinguishes [one physical CRT scale](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md) from separate local representatives.

Let O(x)=(2x³+x)/3. A selector for modulus M chooses exactly one positive-index O(x) in each residue class. Let W(M) be the least length of a positive integer index window containing such a selector, and D(M) its least possible value span, independently optimized. These measure the price of one extra slot, not existence of a main arithmetic progression or a fixed-slot Pollock proof.

- For A=2ᵃ, W(A)=A and D(A)=O(A)−1 exactly.
- For M=A m, A=2ᵃ, m=3ᵇ, b≥1, put B=(3A−1)m. The explicit prefix [1,B] covers every residue. For fixed A as b→∞,
  
      W(A m) = B + O(A m^(3/4) log m),
      D(A m) = (2/3) B³ + O(A³ m^(11/4) log m).

  The big-O constants can be absolute. In particular the ternary one-slot price is asymptotically (16/3)m³, eight times the leading dyadic price for the same number of residues. Positive indices and one physical interval are essential.

## Exact residue fibers and the short prefix

At 2 the denominator 3 is invertible and O is an odd-derivative permutation modulo every 2-power. An index window covering A different residues needs at least A indices; [1,A] covers, and the increasing first differences of O give the least value span there.

At 3, write x=3u+r for r=0,1,2. Then

    O(3u+r)=18u³+18r u²+(6r²+1)u+O(r),

a separate permutation of u mod m in each of the three branches. Hence each target mod M has precisely three index representatives mod P=3Am, all with the same residue t mod A and distinct residues mod 3. On their ternary side they are the distinct roots of the monic cubic obtained from 2x³+x−3 target=0 mod 3m. Vieta is valid over this ring: the successive root differences are units. Their sum is 0 mod 3m. In their canonical representatives x in [1,P], it follows that (x+y+z)/P is an integer multiple of 1/A, and its residue modulo 1 is l/A with l≡3t·(3m)⁻¹ mod A. As t varies, l covers all classes mod A. If all three x exceeded B=P−m, their sum would be strictly between 3P−3m and 3P, impossible. This proves the universal prefix, including when an index is 0 modulo P.

## Why no substantially shorter physical window works

For each fixed t mod A the inverse-fiber pairs are equidistributed on the real torus formed by x/P and y/P, with rectangle discrepancy O(m^(−1/2) log²m), uniformly in t. Here only pairs with distinct residues mod 3 are counted. We give the proof to keep the physical height claim separate from mere CRT.

Put H=3m, and take coordinates u=x−y, v=x+y on the two ternary index registers mod H. The full pair locus is u²+3v²≡−2 mod H. It is exactly two analytic graphs u(v), one per sign mod 3. For a primitive frequency (e,f) modulo 3ⁿ, split v into v₀+3ᵏw with k=ceil(n/2), j=n−k. Expanding the square equation gives u(v)=u(v₀)−3v₀/u(v₀)·3ᵏw mod 3ⁿ. Summing in w vanishes unless f−3ev₀/u(v₀)=0 mod 3ʲ. If f is a unit there is no solution for j≥1; otherwise e is a unit. The map v↦v/u(v) is bijective on every 3-power (it is linear with a unit mod 3, and its derivative −2/u(v)³ is a unit). There are at most 3 solutions modulo 3ʲ, and at most 3·3^(k−j) choices for v₀. Thus the unnormalized sum per branch is O(3^(n/2)). At smaller conductor, the normalized bound is O(3^(−n/2)) with n the conductor exponent.

On a fixed t, CRT writes x=t+A k_x with k_x mod H. Normalized real coordinates are k_x/H+t/P, so affine changes of variables, and the invertible u,v change, preserve the 3-conductor of a frequency. Apply the [Erdős–Turán–Koksma inequality](https://www.impan.pl/shop/publication/transaction/download/product/82627#page=3) with truncation H−1. Group nonzero frequencies by s=min(v₃(e),v₃(f)), taking v₃(0)=∞. The bound per group is O(H^(−1/2) 3^(s/2)) times its harmonic weight. The total harmonic weight of pairs with both coordinates divisible by 3ˢ is O(3^(−s) log²H), excluding (0,0). Summing gives the claimed discrepancy.

Now take any phase j/(3A). Choose t so that 3 times this phase has the required sum l/A. The discrepancy estimate places both x/P and y/P within δ=O(m^(−1/4) log m) of the phase, with δ chosen with a sufficiently large absolute constant. The third root is then within 2δ of the same phase by the exact sum law. Thus each point of the evenly spaced 3A-grid has a fiber confined to its O(δ)-neighborhood. A covering index window must meet each such fiber; its complement cannot be longer than 1/(3A)+O(δ) on the P-circle. Intervals of length at least P already meet the lower bound trivially. Thus W≥B−O(Pδ), and the prefix proves the claimed estimate for W. For any fixed window length the least octahedral span is bounded below by the span at starting index 1, by increasing first differences. Combine this observation with the prefix and the estimate for W to get D.

## Cost in actual consecutive totals

Suppose an independent main bank supplies C+M j for 0≤j<L. Append the selector values s_r with one in each residue. In each residue the support is a consecutive progression of length L. Once L is sufficiently large, the maximal consecutive interval is exactly from C+max s_r−M+1 to C+min s_r+ML−1, both inclusive. At both ends the next integer is missing. The optimized length is therefore ML+M−1−D(M). (The statement fixes one representative in each residue; multiple representatives or two new slots are different optimization problems.) For M=4 this recovers 4L−40. For large smooth CRT moduli the deduction quantifies the height cost of reserving a single physical selector.

The offset ideas came from [Vitali selection with preserved addresses](https://github.com/eliottcassidy2000/math/commit/0d00dcfe8a470950526bbd80c3f4fd8693260960) (the omitted arc must contain a whole inverse fiber), the [ramified Pisano comparison](https://github.com/eliottcassidy2000/math/commit/e006bb6c57f4ff2f3e251c8cdc893a48785910a0) (retain the marked CRT phase), and the [998001 carry lift](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) (integrality demands an additional ternary digit).

## Finite replay

The least-span scan need only start in one period: translating any later window down by P preserves all residues and decreases its span. The scan confirms exact inverse fibers and the prefix in 24 cases. At b=8 it returns [start,end]=[80,13042] for A=1, [110,32695] for A=2, and [504,71667] for A=4.

```js
const O=n=>(2*n*n*n+n)/3;
function test(a,b){
 const A=2**a,m=3**b,M=A*m,P=3*M,R=Array.from({length:M},()=>[]);
 for(let n=1;n<=P;n++)R[O(n)%M].push(n);
 for(const r of R)if(r.length!==3||r.reduce((x,y)=>x+y)% (3*m)!==0||new Set(r.map(x=>x%3)).size!==3||new Set(r.map(x=>x%A)).size!==1)throw Error("fiber");
 const B=(3*A-1)*m;if(R.some(r=>r[0]>B))throw Error("prefix");
 let j=0,c=0,F=new Int32Array(M),span=Infinity,pair=[];
 for(let i=1;i<=P;i++){
  while(c<M)if(F[O(++j)%M]++===0)c++;
  let d=O(j)-O(i);if(d<span){span=d;pair=[i,j];}
  if(--F[O(i)%M]===0)c--;
 }
 return [a,b,B,...pair,span];
}
const d=[];
for(let a=0;a<=2;a++)for(let b=1;b<=8;b++)d.push(test(a,b));
console.log(d.filter(x=>x[1]===8));
```
