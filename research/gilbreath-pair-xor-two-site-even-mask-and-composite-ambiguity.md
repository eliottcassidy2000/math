# Pair reads: exact even-order budgets for a two-site shore, and a composite-modulus ambiguity group

Start with [Shannon's graph of pair differences](https://github.com/eliottcassidy2000/abstract-structures/commit/9c81a8fd5200444d3917e92aea05753be0f484f3) and [Hadamard's all-lie bounds at odd order](https://github.com/eliottcassidy2000/math/blob/154449c665c8bbfffc25874015836fa2d24021fe/research/gilbreath-pair-xor-arbitrary-lies-exact-odd-order.md). Two extensions below use the same principle: certify only the marked apex functional. They do not assert anything about prime-window frequency.

## Even order, two sites on the small shore

There are N=t+2 free bits, t even, with a target equal to the XOR on A={a,b}, the other shore B of size t, and trusted total parity. Each physical pair can be read only once. A cut is relevant exactly when it has one site in A and an odd number in B. Write k for the required minimum edge count across any relevant cut; this corrects e lies and f flagged erasures if k=2e+f+1.

For t>=4 the exact fixed bank size is
```
2k−1                       for 1≤k≤t+1,
2t+1 + t(k−t−1)/2          for t+1≤k≤2t,
impossible                  for k>2t.
```
For t=2, the minima at k=1,2,3,4 are 1,2,4,6 (and larger k is impossible).

**First lower bound.** Average over a uniformly chosen site in A and a uniformly chosen odd subset of B. Edge ab is always cut. Every cross edge and every internal B edge is cut half the time when t>=4; for the latter, any two specified B bits are uniform under the odd parity condition. Thus each bank of cost E has average cut at most (E+1)/2.

**Second lower bound.** Average only over cuts consisting of one site in A and one in B. If x is the indicator of ab, y counts A–B edges, and z counts B-internal edges, the sum of their cut sizes is 2t x + t y +4z. It is at least 2tk. At a fixed number E=x+y+z, this sum is at most 2t+2t²+4(E−1−2t): rewrite it as 4E+(2t−4)x+(t−4)y and use x≤1, y≤2t. This proves the second bound, including when t=4. For t>4 equality in the upper regime requires ab and **all** A–B pairs in any optimal bank.

**Matching constructions.** Through k=t+1, take ab plus both edges to each of k−1 helpers in B. Every relevant cut crosses one edge per helper, so its size is exactly k. Above t+1 use ab and all 2t cross edges, and place a graph on B with degree q=k−t−1. For q=1 take a perfect matching, since every odd cut crosses a matched pair. For q≥2 use a connected q-regular circulant, whose edge connectivity equals its degree by Hadamard's argument. Every relevant cut splits B in an odd subset. This attains the second formula. In the complete graph the smallest cut is a mixed pair with 2t edges. When t=2 there are two distinct relevant cut partitions; both internal pairs cross both, and each cross edge crosses only one. This gives the four stated minima. For N=6 and a two-site mask, the budgets for zero, one, two, and three lies are **1, 5, 9, 13**; four lies are impossible.

This is exact for a two-site marked target. A two-site smaller shore does not arise from the literal Gilbreath Lucas mask at even N: width w is then odd, the number selected is 2^popcount(w)−4, and a complementary shore of size two forces w=2^popcount(w)+1, hence w=5 and the mask is constant. The two-site theorem is therefore a benchmark for general marked XOR targets. The next case does apply to literal Gilbreath masks.

## Four-site shore: the exact threshold-four budget

If |A|=4 and |B|=t≥4 is even, the exact cost at k=4 is **8, 9, 10** for t=4, t=6, and t≥8 respectively. This includes width eleven (four selected and four omitted free positions), with one lie and one flagged erasure.

Let b be the minimum degree in B. If b=0, the mixed two-site cuts involving an isolated B vertex force each A vertex to have degree at least 4. At most six edges are internal to A, so there are at least 16−6=10 edges. If b≥1, let a be the minimum degree in A. A mixed two-site cut gives a+b≥4, hence total degree is at least 4a+tb≥16+(t−4)b≥t+12. These cases give the claimed lower bound. For t=4,6, the complete A graph plus a disjoint perfect matching on B crosses at least 3+1=4 edges on every relevant cut, with cost 6+t/2. For t≥8, take the complete A graph and join all four vertices to one common B helper. The odd A split crosses three internal edges and at least one helper edge. This costs 10.

## Pair differences over a composite modulus: count the remaining answer residues

Now take the noiseless pair-difference graph over Z/m, and give the observer only the trusted first moment, not a full histogram. For each connected component j write n_j for its size and C_j for its summed apex coefficient. The graph reads leave a common offset per component. Let
```
g = gcd(m,n_1,...,n_c),
D = gcd(m², m n_j, m C_j, n_i C_j − n_j C_i for all i,j).
```
Then the compatible apex residues form a coset of a subgroup of order **mg/D**. In particular a singleton answer is equivalent to D=mg, or to one common λ with C_j = λ n_j modulo m for all j. This incorporates size divisibility, so dividing each C_j by n_j separately is not valid over composite moduli.

Indeed the component offsets u give the image of the stacked pair (sum n_j u_j, sum C_j u_j). Its order is m²/D: adjoin m times the two basis vectors to the integer columns (n_j,C_j), whose lattice index is the gcd of all 2×2 minors. The first-coordinate image has order m/g, so the quotient of these orders counts the ambiguity. If the target factors through the first coordinate, any homomorphism from g Z/m into Z/m sends g to a multiple of g and is multiplication by a common scalar λ; this gives the mean criterion without dividing by any n_j.

At width nine on an all-positive tape, the free coefficients at positions 2,...,7 are (0,0,2,2,0,0) mod 4. With pairs {2,4},{3,5},{6,7}, the component sizes are (2,2,2) and coefficient sums are (2,2,0). Here g=2,D=4: observations get the apex parity exactly but leave two possible answers mod 4. This is a concrete higher-precision distinction in the observation model. Strict chambers admit any modular residue choices by sufficiently dilating a strict template and applying bounded sitewise edits.

There is also a precision-specific refinement of the individual-query model. **For any fixed palette at a prime-power modulus, adaptivity still cannot beat the best fixed individual bank.** Let g be the gcd of the modulus and all palette differences, and group coefficients modulo m/g. A pair of palette values attains exactly g as its difference gcd at prime-power modulus; keep one of each unqueried in the adversary's reserve until only two sites remain, filling other requests arbitrarily from nonreserved copies. If less than N minus the largest grouped class has been queried, two distinct classes remain and swapping the reserved values changes the result. The fixed upper bound uses that all unread values lie in one residue class modulo g and derives their sum from the known histogram. The same proof works at composite m whenever a pair in the palette attains the full gcd (in particular for a two-value palette). The unrestricted worst-case composite budget already follows from Shannon's binary-palette result.

## Direct finite checks

```js
const pop=n=>{let k=0;for(;n;n&=n-1)k++;return k};
for(const t of [2,4]){
 const N=t+2,E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push([i,j]);
 const C=[];for(let s=0;s<(1<<N);s++)if(pop(s&3)===1&&pop(s>>2)%2)
  C.push(E.reduce((u,[i,j],k)=>u|((((s>>i)^(s>>j))&1)<<k),0));
 const opt=Array(2*t+1).fill(Infinity);
 for(let G=0;G<(1<<E.length);G++){
  const k=Math.min(...C.map(c=>pop(c&G))),n=pop(G);
  for(let j=1;j<=k;j++)opt[j]=Math.min(opt[j],n);
 }
 for(let k=1;k<=2*t;k++){
  const w=t===2?[0,1,2,4,6][k]:k<=t+1?2*k-1:2*t+1+t*(k-t-1)/2;
  if(opt[k]!==w)throw Error([t,k,opt[k],w]);
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let m=2;m<=11;m++)for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let u=0;u<m;u++)for(let v=0;v<m;v++){
 const g=gcd(m,gcd(a,b)),D=[m*a,m*b,m*u,m*v,a*v-b*u].reduce(gcd,m*m),S=new Set();
 for(let x=0;x<m;x++)for(let y=0;y<m;y++)if((a*x+b*y)%m===0)S.add((u*x+v*y)%m);
 if(S.size!==m*g/D)throw Error([m,a,b,u,v]);
}
```

## Archive lenses

- [Heawood flag cut calibrations](https://github.com/eliottcassidy2000/math/commit/c3d9dd1c6c7c1713468f537c01aa00328af38cec) use edge reliability against all relevant cut phases. The present two distributions over cuts expose the exact trade between internal edges and shared helpers.
- [Conductor-45 integral normalization](https://github.com/eliottcassidy2000/math/commit/25ecafafefa98b3e40c4c8a11a0107a10c26e786) separates rational rank from integral lattice image. Here the 2×2 minors already price every composite precision of the observed output.
- [Three-terminal Mondrian response](https://github.com/eliottcassidy2000/math/commit/3b8e4d2b216faf19db9dd75dd886079cffdd5834) retains only a terminal response after eliminating internal variables. Here elimination leaves one constant per component and only two rows are needed to price the remaining ambiguity.
