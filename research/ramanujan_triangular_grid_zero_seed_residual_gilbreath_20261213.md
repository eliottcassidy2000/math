# The half-speed triangular grid, zero seeds, and a Gilbreath residual bound

Three distinct operations are at play: factor a marked grid cell, sum an impulse, and curry the absolute-difference triangle by its unread suffix. They share coordinates or Pascal coefficients; they do not preserve the same information.

## 1. A literal Pythagorean triangle on the half-speed grid

Index cells by integers x,y. The marked diagonal coordinates are m=x+y−1 and n/2=(x−y)/2. The cell value is
```
f(x,y) = mn/2 = T(x−1)−T(y−1),     T(j)=j(j+1)/2.
```
At (0,0),(1,0),(0,1),(1,1), the factors are respectively (−1,0),(0,1/2),(0,−1/2),(1,0). The crossing of the two continuous zero lines is at the center of that square, not at a cell. The two reflected outward tails on each axis give equal copies because T(−j−1)=T(j). In the perpendicular direction the two tails have the opposite sign. Taking absolute values forgets which direction was read. The m,n lattice is exactly the integer pairs of opposite parity, since x=(m+n+1)/2, y=(m−n+1)/2. This recovers the one-axis [June parity-routed factorization](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md) while keeping the second coordinate.

In the wedge x>y≥1 the three readings
```
(4f, m²−n², m²+n²)
```
are the even leg, odd leg, and hypotenuse. They give each primitive positive Pythagorean triple once, after imposing gcd(m,n)=1: this is Euclid's opposite-parity parameterization and the displayed affine inverse. The product f alone forgets the slope. For f=6 the pairs (m,n)=(12,1),(4,3) give (24,143,145) and (24,7,25).

The precise sphere is the marked projective slope [m:n] in the Riemann sphere CP¹. The map [m:n] ↦ [m²−n²:2mn:m²+n²] parametrizes the complex conic X²+Y²=Z², with inverse [Z+X:Y] or [Y:Z−X] on the complementary patches. It is the homogeneous slope that's compactified, not the absolute-difference rule. This distinguishes the [archived Riemann-sphere Collatz lane](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca), which concerns rational approximants rather than this conic.

## 2. A zero in ones versus a zero in twos

Let S be the strict running sum (Sa)(n)=sum over 0≤j<n of a(j). Then S fixes the binomial basis up to a degree shift: S binom(n,k)=binom(n,k+1). Thus T(n−1)=binom(n,2) seeds binom(n,d) by d−2 more sums. The k-gonal count is (k−2)binom(n,2)+n, so it changes the constant second difference, not the summation rule. For the single zero input 1−δ₀, the loss against the integrated all-ones reference is exactly S^d δ₀(n)=binom(n−1,d−1) for d≥1,n≥1. This is a boundary-shifted simplex coefficient, not the entire sequence. It is the local operator version of the [March simplex/cuboid binomial inversion](https://github.com/eliottcassidy2000/math/blob/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf/05-knowledge/results/packing_both_directions.out).

In contrast, absolute difference on {0,2} is exactly twice adjacent XOR after division by two. A single zero in a constant two row becomes two pulses on the first difference and a Pascal-mod-2 stencil thereafter. The signed Pascal rule does not simulate general inputs: (0,1,2) and (0,1,0) share all input parities, yet their signed second differences differ and their absolute second differences both vanish. For a contrast within the absolute rule, (0,0,0) and (0,0,2) have identical input parity but absolute apices 0 and 2.

In the prime drawing, 3 is the distinguished odd start after 2, and the displayed zero comes from equal gaps 3→5 and 5→7. All normalized gaps through the endpoint 23 are binary because all these gaps after 3 are 2 or 4. The next gap 23→29 introduces a 2 in the normalized alphabet. [Chase–Hunter–Tao, §§1.1, 1.4, 5.3](https://arxiv.org/html/2607.08712v1) identify the normalized input, prove a result for independent random gaps, and obtain deterministic obstructions via a decomposition into comparatively long constant-alphabet blocks under hypotheses. Neither the initial zero nor the small initial binary array rules out those obstructions for actual primes.

## 3. Currying the apex provably needs an unbounded register

Curry the apex by its suffix: a prefix u represents the map v ↦ apex(u concatenated with v). Even on the binary difference automaton (adjacent XOR), all 2^N prefixes of length N give distinct maps, including when the output is only the test “apex equals zero.” Choose a power K of two with K≥N. For 0≤j<N append zeros to total width K+j+1. The apex is the read of (1+S_shift)^(K+j), with S_shift moving one place along the input. Over F₂,
```
(1+S_shift)^(K+j) = (1+S_shift^K)(1+S_shift)^j.
```
The shifted copy sees zeros. The other copy sees only u₀,…,uⱼ and has coefficient one on uⱼ. These N suffix tests are an invertible triangular system. The same argument gives pairwise distinguishability: take j to be the first mismatch. Thus a deterministic streaming machine with no ability to revisit its input needs at least N bits of state after N cells in the worst case. In particular there is no single finite-state machine for the unrestricted apex language, even for merely deciding whether the absolute apex is at most one: replace each binary digit by 0 or 2 so the two possible outputs become 0 and 2. This lower bound is on a uniform prefix register, not on fixed promised cones or on actual prime inputs.

The same obstruction holds for a two-tap linear automaton a+b S_shift over F_p with a,b nonzero: use a power K of p, and the first N zero-suffix readings have nonzero triangular diagonal a b^j. If the output is only a zero test, adjust the very last letter of that common suffix to make one of the two compared outputs zero. Its coefficient is a unit. There are p^N distinct length-N residuals. This is a transfer to finite-field cellular automata, not a claim of computational universality.

## 4. Exact number of cold reads once a cap-three cone is certified

Use the [earlier cap-three interval polynomial](https://github.com/eliottcassidy2000/math/blob/9a52b512f075feb833733ab4338f4708ae21315d/05-knowledge/results/gilbreath_cap_three_interval_polynomial_20261213.md): at fixed top parity, the apex high bit is an XOR of distinct interval products of zᵢ, where zᵢ=0 for the cold values 1,2 and zᵢ=1 for 0,3. At width at least two its constant term vanishes before pinning, because all-cold words have binary first differences. The first drawn zero is *not* a cold mark in this convention.

Given already certified hot and cold sites, substitute them and cancel duplicates. Surviving nonconstant monomials are intervals in the ordered list of still-free sites. If the constant term is now one, no further cold-only certificates can force the high bit to zero: setting all free sites cold witnesses one. Otherwise a set of additional certified cold sites is sufficient **exactly when it hits every remaining interval**. A surviving nonzero squarefree polynomial takes value one at some completion. For unit-cost reads, the optimal number equals the maximum number of disjoint surviving intervals. Greedily take the right endpoint of the interval ending first, remove all intervals hit, and repeat. The intervals triggering choices are disjoint, giving the matching lower bound. This measures the cheapest positive certificate if those sites can be certified cold; it is not an adaptive guarantee that querying gaps will give cold answers.

Next prime-side test: after independently certifying a cap-three cone, track which surviving interval packings the available arithmetic cold marks can hit. Without control of entry into the cap and of these marks (or an alternative deterministic obstruction test), Gilbreath remains open.

## Replay

```js
function apex(a){
 a=a.slice();
 for(let n=a.length-1;n>0;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
 return a[0];
}
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let recover=0, certificates=0, charts=0;
for(let n=1;n<=8;n++){
 const K=2**Math.ceil(Math.log2(n));
 for(let b=0;b<1<<n;b++){
   const prefix=Array.from({length:n},(_,i)=>b>>i&1),q=[];
   for(let j=0;j<n;j++){
     let z=apex(prefix.concat(Array(K+j+1-n).fill(0)));
     for(let i=0;i<j;i++)if((i&j)===i)z^=q[i];
     q.push(z);recover++;
   }
   if(q.some((v,i)=>v!==prefix[i]))throw Error("prefix");
 }
}
function intervals(p){
 const n=p.length, rows=[p], masks=new Set();let w=[1];
 for(let t=1;t<n;t++) rows.push(rows[t-1].slice(1).map((x,i)=>x^rows[t-1][i]));
 function flip(x){if(masks.has(x))masks.delete(x);else masks.add(x);}
 for(let t=n-1;t>=0;t--){
  const b=Array(n-t+1).fill(0);
  for(let i=0;i<w.length;i++)if(w[i]){
   if(rows[t][i])flip(((1<<(t+1))-1)<<i);
   else if(t===0){flip(0);flip(1<<i);}
   else {b[i]^=1;b[i+1]^=1;}
  }
  w=b;
 }
 return [...masks];
}
for(let n=2;n<=9;n++)for(let p=0;p<1<<n;p++){
 const F=intervals(Array.from({length:n},(_,i)=>p>>i&1)).sort((a,b)=>Math.clz32(b)-Math.clz32(a));
 if(F.includes(0))throw Error("constant");
 let g=0;for(const m of F)if((m&g)===0)g|=1<<(31-Math.clz32(m));
 let optimum=n;
 for(let z=0;z<1<<n;z++)if(wt(z)<optimum&&F.every(m=>m&z))optimum=wt(z);
 if(optimum!==wt(g))throw Error("greedy");
 certificates++;
}
for(let x=-25;x<=25;x++)for(let y=-25;y<=25;y++){
 const m=x+y-1,n=x-y, f=m*n/2,T=j=>j*(j+1)/2;
 const u=2*m*n,v=m*m-n*n,w=m*m+n*n;
 if(f!==T(x-1)-T(y-1)||u!==4*f||u*u+v*v!==w*w||(m+n)%2===0)throw Error("chart");
 charts++;
}
console.log({recover,certificates,charts});
```
