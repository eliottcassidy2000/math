# A Gilbreath reset is a unit-height walk one row earlier

**Exact without a global cap:** translate an entire inter-reset episode, including its closing odd value, into a walk in its parent row. **Exact under independent capped sampling of that parent row:** a path-graph counting formula and the sharp uniform exponential price. No analogy here establishes a prime distribution claim.

## Integer episode, not just a parity decoder

Let a=(a_0,a_1,…) be a row of nonnegative integer heights and b_j=|a_(j+1)−a_j|. Suppose the leading m≥1 entries of b are odd and b_m is even. Thus a has m parity-changing jumps followed by one parity-preserving jump. Adjacent XOR shortens the initial constant parity run by one each tick. The wall starting at b therefore reads odd at time 0, even at 1,…,m−1, odd again at m.

All of those wall values are binary iff b_0=…=b_(m−1)=1 and b_m∈{0,2}. If the first nonunit jump among the m odd jumps is at index j, the first failure is at wall depth j, of height b_0 if j=0 and b_j−1 otherwise. If all m odd jumps are unit, the next odd reset is exactly |b_m−1|. Indeed the prefix of ones produces zeros after one difference. When an outlying value is appended to that prefix, |outlier−1| travels through the zero triangle to the apex. This proves both the failure formula and the closing gate. An infinite run has the same criterion on every finite prefix without the closing gate. The parent tapes (0,1,0,0) and (0,1,0,4) have identical parity and identical interior unit jumps, but only the latter fails at the next reset.

Compare [Fermat's cap-free constant-base criterion](https://github.com/eliottcassidy2000/math/blob/85e0eda73fe1d28e59ac64f439b60200f9cea716/research/fermat_gilbreath_marked_k4_even_block_restart_20261213.md), [the marked K4 reset](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md), and [the all-width cap-two XOR inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md). The new view is the parent unit walk with an explicit final same-parity edge and the spectral count below. The [August four-vertex Walsh chart](../07-reflections/tetrahedral-k4-haar-xor-cycle-bridge-codex-20260816.md) supplies the marked interaction, not the integer jump magnitude.

## Exact count and sharp uniform rate

Sample a independently and uniformly from 0,…,B, conditioned on the admissible parity pattern above, with B≥1. This is an experiment at the parent row, not independence of the transformed prime rows. In [Chase–Hunter–Tao §5.3](https://arxiv.org/html/2607.08712v1#S5.SS3), two-height blocks are used as contraction witnesses; here the counted objects are unit walks in a specified alternating parity stretch.

Let A be the adjacency matrix of the height path on 0,…,B. Write n_0,n_1 for the parity-class sizes, u_e for the initial parity indicator vector, f=e+m mod 2, and E_{ij}=1 iff |i−j| is 0 or 2. The exact success count is u_e^T A^m E u_f. Its denominator is the product of prescribed parity-class sizes on the m+2 parent positions. The terminal gate E makes the count include the next odd wall tick.

Sine vectors sin((i+1)kπ/(B+2)) diagonalize A by the neighboring-sine identity, so its norm is λ_B=2cos(π/(B+2)). Dropping the closing constraint can only increase probability. Cauchy–Schwarz gives numerator at most n_e λ_B^m when m=2k, or √(n_0n_1)λ_B^m when m=2k+1. In the first case the denominator without the closing constraint is n_e^(k+1)n_(1−e)^k, and in the second it is (n_0n_1)^(k+1). Thus the full success probability is at most (λ_B/√(n_0n_1))^m. At fixed B that rate is exact along both parity subsequences: A² on each parity class is primitive (connected with a positive diagonal), and its positive principal vector pairs positively with the starting and closing vectors. For odd m insert one A, which sends the other positive vector into positive entries.

At B=1 and B=2 all alternating jumps are unit and the closing test is automatic. Among B≥3, the highest rate is φ/2=(1+√5)/4 at B=3. At B=4 it is 1/√2; at B≥5 it is ≤2/3 from the class sizes. Thus (φ/2)^m is a sharp uniform exponential bound in these independent models, not on primes. At cap three the forbidden alternating edge of the four-height path is precisely 0–3. Equivalently, mark extreme height 0 or 3 with 1 and inner height 1 or 2 with 0. Prescribed parity makes this bit coding bijective and the unit rule forbids exactly consecutive 1s. This gives the cap-three Fibonacci count F_(m+3) for m+1 sites under the usual indexing F_0=0, F_1=1. The closing edge is automatic, so its extra choice cancels from the probability.

**Prime target:** locate each episode by its free parity record, then show the actual marked parent segment obeys unit jumps and the closing 0-or-2 condition. No global wedge is required for this criterion. A fixed finite list of checked resets does not control late episodes; no theorem here says that the stated spectral rate applies to them.

## Replay (218388 episodes)

```js
function wall(a){let w=[];for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))w.push(a[0]);return w}
let checks=0;
for(let B=1;B<=5;B++)for(let n=3;n<=7;n++){
 const counts=new Map();
 for(let z=0;z<(B+1)**n;z++){
  const a=Array.from({length:n},(_,i)=>Math.floor(z/(B+1)**i)%(B+1)), b=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
  const m=b.findIndex(x=>x%2===0);
  if(m<1)continue;
  const w=wall(a).slice(1,m+2);let bad=b.slice(0,m).findIndex(x=>x!==1);
  if(bad<0&&b[m]>2)bad=m;
  if(w.findIndex(x=>x>1)!==bad)throw Error("first failure");
  if(bad>=0&&w[bad]!== (bad===0?b[0]:Math.abs(b[bad]-1)))throw Error("height");
  checks++;
  if(m!==n-2)continue;
  const key=a[0]%2,c=counts.get(key)??[0,0];
  c[0]++;c[1]+=(bad<0);counts.set(key,c);
 }
 for(const [eps,[total,good]] of counts){
  const m=n-2,h=[Math.floor(B/2)+1,Math.ceil(B/2)], p=(eps+m)%2;
  let v=Array.from({length:B+1},(_,i)=>+(i%2===eps));
  for(let j=0;j<m;j++)v=v.map((_,i)=>(v[i-1]??0)+(v[i+1]??0));
  const num=v.reduce((s,x,i)=>s+x*[i-2,i,i+2].filter(j=>j>=0&&j<=B&&j%2===p).length,0);
  const den=Array.from({length:m+1},(_,i)=>h[(eps+i)%2]).reduce((u,v)=>u*v,h[p]);
  if(num!==good||den!==total)throw Error("transfer");
  const rate=2*Math.cos(Math.PI/(B+2))/Math.sqrt(h[0]*h[1]);
  if(good/total>rate**m+1e-12)throw Error("spectral bound");
 }
}
console.log(checks);
```
