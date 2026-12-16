# Infinite admissible mixed Pascal trains have optimal exponential base two

In the [width-eight all-seam model](https://github.com/eliottcassidy2000/math/blob/3711f04dd6e8020ca91f45e44aa975a8d21e6a66/research/gilbreath-mixed-pascal-train-nongreedy-frontier.md), start with the even alternating letter 1 and full letter 5. Use the same positive C,K for all later marks, with 3∤C. Each seam must give its own first strict exceedance at local depth b; all the offsets of the joined train must miss at least one residue at every prime. The same definitions work at any fixed dyadic b≥4. Let H_N be the minimum largest gap for N blocks.

**Theorem.** For each such fixed width,
```
2^(N-2) · 6 < H_N ≤ 2^N exp(O_b((log N)^2))    (N≥3),
lim (H_N)^(1/N) = 2.
```
Moreover, for every ε>0 there is one infinite admissible train with gap scale growing at exponential rate less than 2+ε. Any fixed initial finite train satisfying the seam and wheel tests may be retained up to one common multiplication of its gaps. This does not keep a numerical cap on the original prefix.

All admissibility here concerns residues of offsets. Every finite prefix permits a common CRT origin, but the theorem asserts neither one integer origin avoiding every prime in the infinite train nor an occurrence among consecutive primes.

## Strict local doubling and a longer word with a rational fixed point

For a seam between letters c,d, a block has first read C+cK, then either cK once (alternating) or zero, then zeros up to depth b−1. At depth b the read is |d−c|K, for either first mask, because the next block starts on its mark. A decreasing positive letter cannot exceed the threshold. Writing G=C+cK and G'=C+dK, the first hit is thus equivalent to G'>2G, giving the lower bound.

Keep any fixed valid prefix ending at offset T, with largest gap H and parameters C,K. Its ternary condition forces C≡K mod 3, a unit; all accepted full letters must give a gap divisible by 3. Fix k≥3. Let R be the smallest integer strictly above 2^k that is 1 mod K. Choose δ>0 congruent to −C mod K and 0 mod 3, possible since K is a unit mod 3. Choose A a positive multiple of 3K of size O(2^k), with the implied constant depending only on the prefix and b. Define
```
g_j=A·2^j−δ,  0≤j<k;       D=b Σ g_j.
```
Specifically take A large enough that g_0>2H, (R−2^k)A>(R−2)δ, and D>(R−1)T. All three inequalities are possible with A=O(2^k): R−2^k is between 1 and K, and D grows as bA(2^k−1) after subtracting bkδ.

Append k full blocks of gaps g_0,…,g_(k−1), then repeat them at multipliers R,R²,… . Each new gap remains congruent to C mod K and 0 mod 3, so defines a positive full letter. Internally g_(j+1)=2g_j+δ. The second inequality on A gives Rg_0>2g_(k−1), including every period boundary. Thus every seam passes.

Let B run over the offsets in a single full-block word, from 0 to D. At repetition n the actual address is
```
T + D (R^n−1)/(R−1) + R^n B
  = c* + R^n (B + D/(R−1)),    c* = T−D/(R−1).
```
The fixed point c* is negative, so no prefix address equals it. For a prime not dividing R(R−1), the only way the wheel can hit c* is if p divides a numerator (R−1)B+D, or (R−1)(a−T)+D for a prefix address a. The lists have only O_b(k) nonzero integers. This is the key difference from using an unscaled repeating motif: the terminal return rescales around one omitted address rather than walking through it.

Scale the *entire* tape by the product S of distinct primes other than 3 dividing any of these numerators or R(R−1). At those primes the addresses all collapse to zero. Every remaining prime other than 3 still misses its fixed point, since the scale is a unit there. At 3, every appended full gap is zero and leaves the prefix's missing class unchanged; scaling by S does not affect it. The scale also preserves the common C/K and all strict hit comparisons. This proves one admissible infinite extension for every k. Its growth rate is R^(1/k)→2.

## What is sharp for a periodically scaled word

A k-block word repeated at an integer scale R has to satisfy R>2^k by chaining its k strict inequalities. Hence R=2^k+1 is best possible in this class. It is attained for every k≥3, taking C=K=1 before common scaling and the explicit word g_j=3(2^(k+j)−1). This proves the exact period-versus-rate law (2^k+1)^(1/k) for this finite-description class. In particular, no such fixed word attains base 2 itself.

For contrast, the [nonperiodic omitted-residue construction](https://github.com/eliottcassidy2000/math/blob/029e9ea29cfc94f434374a1469ed9c2e33640e09/research/gilbreath-infinite-mixed-pascal-train-sharp-doubling-rate.md) attains Θ(2^N) with the 770-gap prefix unchanged at width eight. Its per-step sieve is stronger for unrestricted growth; the result here instead prices periodic descriptions and gives an explicit finite list of exceptional primes for the entire infinite word.

## Quantitative bound for optimal finite trains

For the fixed two-block beginning, there are O_b(k) test numerators, each of size exp(O_b(k)); hence log S=O_b(k²). Before scaling, the largest gap in N blocks is at most O_b(2^(N+k))·exp(O_b(N·2^(−k)/k)): split the tail into full cycles and one partial cycle, and use R=2^k+O_b(1). Take k=max(3,ceil(log₂ N)). The upper bound follows, including the leading base 2. No assumption on prime patterns or size of primorial errors is used.

## An exact infinite example at width eight

Use C=K=1 before scaling and the three full gaps 21,45,93, multiplied by 9 on each repetition. The common origin of the later residue tests is the rational fixed point −99. In this family the minimum scaling factor is 2894737871874699722824555020933446321390. Instead of scaling every candidate prime, the code finds exactly the ones that fill, by closing the finite normalized residue state (seam address, multiplier) on each candidate wheel. Exponent base is 9^(1/3).

```js
const b=8,R=9,g=[21,45,93];
const offs=g=>{const a=[0];for(const d of g)a.push(a.at(-1)+d);return a;};
const A=offs([...Array.from({length:b},(_,i)=>i%2?1:2),...Array(b).fill(6)]);
const B=offs(g.flatMap(x=>Array(b).fill(x)));
const T=A.at(-1), D=B.at(-1), pool=new Set();
for(let n of [R,R-1,...A.map(x=>(R-1)*(x-T)+D),...B.map(x=>(R-1)*x+D)]){
 if(n<=0)throw Error("fixed point");
 for(let p=2;p<=n;p++)if(n%p===0){pool.add(p);while(n%p===0)n/=p;}
}
const bad=[];
for(const p of [...pool].sort((a,b)=>a-b)){
 let x=T%p,r=1%p;const states=new Set(), seen=new Set(A.map(a=>a%p));
 while(!states.has(x*p+r)){
  states.add(x*p+r);
  for(const v of B)seen.add((x+r*v)%p);
  x=(x+r*D)%p; r=r*R%p;
 }
 if(seen.size===p)bad.push(p);
}
if(String(bad)!=="2,5,7,11,13,17,19,23,31,37,43,47,53,67,83,97,101,107,109,139,199,223,229,353")
 throw Error(bad);
if(String(bad.reduce((s,p)=>s*BigInt(p),1n))!=="2894737871874699722824555020933446321390")throw Error("scale");
const tape=[...A.slice(1).map((s,i)=>s-A[i]),
 ...[1,9,81].flatMap(r=>g.flatMap(v=>Array(b).fill(r*v)))];
for(let j=0;j<tape.length/b-1;j++){
 let a=tape.slice(j*b,j*b+b+1),h=a[0];
 for(let d=0;d<b;d++){if(a[0]>h)throw Error("early");a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 if(a[0]<=h)throw Error("missing hit");
}
```
