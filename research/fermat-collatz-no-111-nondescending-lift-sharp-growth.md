# The no-111 ascent obstruction has a sharp exponential rate

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x. For a length-n parity word, call the class **universally nondescending through n** when every positive integer lift in that class has T^i(x)≥x for i≤n. Let B_n count those classes with no consecutive block 111.

**Result.** For ρ=log(2)/log(3), μ=ρ/(1−ρ), let x>0 be the unique root of
```text
(x+2x²)/(1+x+x²) = μ.
λ = (1+x+x²)^(1−ρ) / x^ρ = 1.282709073838891…
```
Then **B_n = Θ(λ^n/n^(3/2))**. Their natural density at fixed n is B_n/2^n. The arithmetic gives exponentially many whole residue classes where waiting for a three-odd run does not force an earlier descent, but the density of such classes still decays exponentially. This neither exhibits a never-descending positive integer nor proves Collatz.

## Why the slope criterion is exact here

The standard parity-class description is due to [Riho Terras](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers). It also follows by appending two possible lifts x and x+2^j of a j-bit class: their j-th values differ by the odd number 3^k, so they realize the two next parities. Each prefix with k odd steps has T^i(x)=(3^k x+c)/2^i with c≥0. Thus if 3^k>2^i for all nonempty prefixes, every positive lift stays above x. If any prefix has 3^k<2^i, the finite carry cannot keep arbitrarily large lifts above x. Equality is impossible at positive depth. This explains why the count is of **whole classes**, not all individual lifts that survive.

## Count complete blocks

The unique decomposition is into blocks 0, 10, 110 and a terminal run of 0, 1, or 2 odd steps (length zero means no terminal run). Only ends of blocks can be new slope minima. For A_n complete-block survivors, B_n=A_n+A_(n−1)+A_(n−2) with A_0=1 and negative indices zero. The three block increments are j log(3)−(j+1)log(2), j=0,1,2, and their lengths are 1,2,3. No nonempty sum of increments is zero.

For complete words with m blocks and k odd steps, the length is n=m+k. Define Z=1+x+x² and tilt their block probabilities to q_j=x^j/Z. Under these probabilities the mean of j is μ. Write D_n for all complete words of length n with *positive total* increment, ignoring intermediate prefixes. The number with k odd steps is Z^(n−k)x^(−k) times the probability that n−k independent block digits sum to k. That probability is O(n^(−1/2)) uniformly in k, since n−k≥n/3: on [−π,π], the squared modulus of q_0+q_1 exp(it)+q_2 exp(2it) is at most 1−2q_0q_1(1−cos t), and Fourier inversion gives the bound. Sum over k≥ceil(ρ n). The tilted factor decreases geometrically by 1/(Zx) per extra odd step, so D_n=O(λ^n/√n).

For the matching lower bound fix m=floor((1−ρ)n) and k=n−m. Among the block-type counts with total m and digit sum k, there are order √n integer triples within O(√n) of m(q_0,q_1,q_2): adjust the count of digit 2, then solve the other two linearly. Stirling gives each such type at least a constant times λ^n/n words, uniformly on that range. Every cyclic orbit of those words has a positive-prefix representative: start just after the minimum partial sum, using positive total. An orbit has size at most m. Thus A_n is at least a constant times λ^n/n^(3/2).

## Matching prefix upper bound

Apply the [Sparre Andersen–Spitzer identity](https://doi.org/10.1090/S0002-9947-1956-0079851-X) to the block increments, weighting each letter by z^(length). Precisely, introduce a block-count variable v and normalize the letter weights; the identity is homogeneous by block count, so clearing normalization and setting v=1 is legal coefficient by coefficient. It gives
```text
Σ A_n z^n =
exp( Σ_(nonempty complete block words w with positive total) z^length(w)/#blocks(w) ).
```
The exponent's coefficient at n is at most 3D_n/n=O(λ^n/n^(3/2)). After scaling z by 1/λ it is bounded coefficientwise by M/(n+1)^(3/2). The sequence a_n=(n+1)^(−3/2) satisfies (a*a)_n≤K a_n: split the sum at n/2 and use the convergence of Σa_n. Consequently all convolution powers have bounds K^(j−1)a_n, and summing with factorial denominators proves the same O(n^(−3/2)) coefficient bound for the exponential. This matches the rotated lower bound and proves the claimed Θ estimate.

## Exact finite counts

The recurrence retains (odd count, trailing odd run), advances even or odd while the exact power comparison succeeds, and compares independently with actual trajectories of every residue through depth 14.

| n | B_n |
| ---: | ---: |
| 12 | 2 |
| 27 | 22 |
| 30 | 59 |
| 64 | 74130 |
| 75 | 760803 |
| 78 | 1843610 |
| 127 | 182454617922 |
| 256 | 7315849094535030772556768 |

```js
function counts(N){
 const C=[],p=[1n],q=[1n];let a=new Map([["0,0",1n]]);
 for(let i=1;i<=N;i++){p.push(3n*p.at(-1));q.push(2n*q.at(-1));}
 for(let n=1;n<=N;n++){const b=new Map;const add=(k,c)=>b.set(k,(b.get(k)||0n)+c);
  for(const [w,c] of a){const [k,r]=w.split(",").map(Number);
   if(p[k]>q[n])add(k+",0",c);
   if(r<2&&p[k+1]>q[n])add((k+1)+","+(r+1),c);
  }a=b;C.push([...a.values()].reduce((a,b)=>a+b,0n));
 }return C;
}
const C=counts(256);
const at=[12,27,30,64,75,78,127,256].map(n=>[n,String(C[n-1])]);
for(let n=1;n<=14;n++){
 let a=0;
 for(let x=1;x<=2**n;x++){
  let y=x,k=0,r=0,ok=true;
  for(let i=1;i<=n;i++){
   let p=y&1;k+=p;r=p?r+1:0;
   if(r===3||3**k<=2**i){ok=false;break;}
   y=p?(3*y+1)/2:y/2;
  }if(ok)a++;
 }
 if(BigInt(a)!==C[n-1])throw Error("residue replay");
}
if(JSON.stringify(at)!=="[[12,\"2\"],[27,\"22\"],[30,\"59\"],[64,\"74130\"],[75,\"760803\"],[78,\"1843610\"],[127,\"182454617922\"],[256,\"7315849094535030772556768\"]]")throw Error(JSON.stringify(at));
```
This quantifies one obstruction behind the earlier repeated-110 construction. It gives a candidate enumeration method for finite-length **nondescending classes**, not a certificate that a smaller branch joins in time. An actual universal proof still has to rule out an arithmetic seed remaining in these nested families, or supply a different descent route.