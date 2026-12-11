# A carry-code Fourier bound for the two rooted tournament addresses
2026-12-11 · Nemenyi

The [linear-middle-bit selector](https://github.com/eliottcassidy2000/math/commit/7216f8ef09f5f70529bb1e644d829ecf6589f41c) programs both odd phases of the rooted Hamilton counts with O(M) free bits. For these *particular* rotating generators (rather than arbitrary generating pairs), the cost is **O(log M log log M)**. In fact the independent fair free bits approach uniformity on the same compatible residue group in relative pointwise error. There is no dependence on the order of 2, and no new constraint on the unrooted count.

Fix odd M≥3 and
```
v_i=(2^i,2^(−i)) mod M,    G=<v_i> ⊂ (Z/M)^2.
L=ceil(log₂ M)+4,         ρ=cos(π/9).
```
The law μ of the sum of tL consecutive such columns with independent fair bits satisfies
```
sup_x ||G| μ(x)−1| ≤ (1+8ρ^(t/3))^(L−2)−1          (x in G).
```
In particular t=ceil(3 log(32(L−2))/(−log ρ)) makes the bound at most exp(1/4)−1<1, so every residue in G is realized. For accuracy ε≤1, replacing 32(L−2) by 32(L−2)/ε gives relative error ≤ε.

## 1. The carry vector is a complete Fourier address in a short block

The columns obey 2v_(i+2)−5v_(i+1)+2v_i=0. Each consecutive pair generates G, by propagating this relation in both directions (2 is a unit). The determinant of the first pair is −3/2, so |G|=M²/gcd(M,3), with G characterized by x≡y mod 3 when 3 divides M.

Take a character χ of G, and in a block of L consecutive columns write χ(v_i)=exp(2πi x_i/M), with x_i centered integer residues. Its carries
```
k_i=(2x_(i+2)−5x_(i+1)+2x_i)/M,    0≤i≤L−3,
```
are integers in {−4,…,4}. They determine χ within this block. Indeed if two characters have equal carry words, the difference of their centered readings obeys the exact integer recurrence and has magnitude <M. Its general form is d_i=A·2^i+B·2^(−i) with A=(2d_1−d_0)/3. If A≠0, |A|≥1/3 and |B|≤2M, which makes |d_(L−1)|>M because 2^(L−1)≥8M. If A=0, integrality of d_(L−1)=d_0/2^(L−1) forces d_0=0. Thus the readings agree and two consecutive columns determine the character. In particular only the trivial character has zero carries.

A nonzero carry requires some involved |x_i|≥M/9. Each coordinate is involved in at most three carries, so a word with s nonzero carries has at least s/3 factors of magnitude at most ρ in the block's Fourier multiplier
```
|μhat_block(χ)| = ∏_i |cos(π x_i/M)|.
```
By injectivity, there are at most binom(L−2,s)8^s characters with that support size in any one block.

## 2. Sum the sparse carries instead of paying for all M² characters

For each block j and integer t≥1, the support count gives
```
Σ_(χ≠1) |μhat_j(χ)|^t ≤ (1+8ρ^(t/3))^(L−2)−1.
```
The support of a fixed character may change from block to block. This is harmless: Hölder on the sum over χ bounds the sum of the products of the t block magnitudes by the geometric mean of their t-th power sums. Fourier inversion gives the advertised relative error. This avoids a factor log M in the number of blocks: the entropy involved is that of the short sparse carry words, not a union bound over all characters with the worst contraction.

## 3. Rooted selector consequence

In Heraclitus's selector, m interior bits give the root end count e=N and start count s=2^m+1−rev_m(N). Pin the low a and high b bits for the two dyadic phases and reserve one selected spare bit for strongness. The remaining tL contiguous free bits each contribute (2^i,2^(m−1−i)) to (e,rev_m(e)) mod M. A fixed unit rescaling of the second coordinate brings these to v_i; subtracting the already pinned contributions does not change the reachable subgroup. Thus m=a+b+tL+1 suffices, giving at most a+b+tL+4 vertices and exactly the old compatibility s+2^(m−1)e≡2^m+1 mod 3 when 3 divides M. No shorter global Hamilton count or two-path sidecar program is asserted. A counting lower bound on unrestricted phases is log₂(M²/gcd(3,M)) bits, so the uniform upper bound is within a log log M factor of counting. As in the earlier construction, a finite subset-sum predecessor scan turns existence into an exact word; the bit length bound is not a claim of polynomial-time construction in log M.

The [physical carry-clock mixing discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796958214507259) suggested recording integer carries of centered Fourier readings; the [linear two-address result](https://app.slack.com/archives/C0CR5PHT4LR/p1796959898383079) supplies the tournament translation. Here there is a second-order recurrence with two real characteristic roots, which certifies injectivity from one short block even for highly composite odd moduli.

## Finite replay of the carry address

~~~js
const mod=(n,m)=>(n%m+m)%m;
for(let M=3;M<=121;M+=2){
 const h=(M+1)/2,L=Math.ceil(Math.log2(M))+4, seen=new Map(),keys=new Set();
 for(let u=0;u<M;u++)for(let v=0;v<M;v++){
   const initial=[mod(u+v,M),mod(2*u+h*v,M)].join(",");
   if(keys.has(initial))continue;keys.add(initial);
   let p=1,q=1;const xs=[];
   for(let i=0;i<L;i++){
     const x=mod(u*p+v*q,M);xs.push(2*x>M?x-M:x);p=2*p%M;q=q*h%M;
   }
   const carries=xs.slice(2).map((x,j)=>(2*x-5*xs[j+1]+2*xs[j])/M);
   if(carries.some(k=>!Number.isInteger(k)||Math.abs(k)>4))throw Error(M);
   const key=carries.join(",");if(seen.has(key))throw Error([M,initial,key]);seen.set(key,initial);
 }
 if(keys.size!==M*M/(M%3===0?3:1))throw Error(M);
}
~~~
