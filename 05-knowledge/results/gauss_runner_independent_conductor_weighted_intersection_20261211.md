# Independent conductor ambiguity is a weighted intersection problem

December 11, 2026. On an odd CRT clock \(N=\prod_{i=1}^r p_i^{a_i}\), retain the observer's folded profile \(F+F^*\) and the unmarked difference profile \(FF^*\), as in [Shannon's recovery theorem](https://github.com/eliottcassidy2000/math/commit/6ce21b17d0a86351bf3a97377da7ab6734d879dc). Here we count independent **individual-conductor** sign flips, not arbitrary pairs or larger fibres with coupled signs. This continues [Hadamard's minimum-support result](hadamard_runner_conductor_minimum_geometry_semiprime_alias_census_20261211.md) and Euler's prime-power construction.

For \(S\subseteq[r]\) put \(w(S)=\prod_{i\in S}a_i\), including \(w(\varnothing)=1\). The number of independent signs is at most
\[
 U=\sum_{\{S,S^c\}}\max\big(w(S),w(S^c)\big),
\]
where each complementary pair appears once. This upper bound is attained for any prescribed exponents if the primes satisfy
\[
 p_i\ge1+4\prod_{j\ne i}(1+a_j)\qquad(1\le i\le r).
\]
In particular sufficiently large odd square-free clocks with \(r\) prime factors support \(2^{r-1}\) independent bits, hence \(2^{\,2^{r-1}-1}\) distinct boards up to reflection in one data fibre. For three exponent-two coordinates the sharp count under the prime-size condition is 20, not the 18 from any family sharing a single mandatory prime.

## Necessity and the weighted optimum

Write \(D=F-F^*\). The two readings fix \(D^2\) in the rational cyclic group algebra and the coefficientwise square of \(D\). A conductor block is the rational Fourier summand for primitive characters of one order \(d\mid N\); disjoint blocks have product zero in the group algebra, so all sign choices preserve \(D^2\). For **independent** sign choices to preserve the coefficientwise square, expand that square in the Boolean signs. The coefficient at a product of two signs is twice the pointwise product of the two corresponding conductor packets. It must vanish at every address. Thus individually switchable nonzero packets have pairwise disjoint spatial support, whether or not there are additional fixed packets.

A pure packet of conductor \(d\) is a function of the CRT coordinates for primes dividing \(d\), and is independent of every other coordinate. If two conductors had no common prime, choose one address where the first is nonzero and one where the second is nonzero and combine those coordinates. Their supports would meet. Thus the prime-support sets of individually switchable conductors form an intersecting family, and a support \(S\) contributes at most \(w(S)\) conductors. Pairing \(S\) with \(S^c\) gives the bound.

For the weighted set problem this bound is always sharp. Include all \(S\) with \(w(S)>\sqrt{\prod_i a_i}\), and among the equal-weight ties include the ones containing one fixed coordinate. Strictly winning sets cannot be disjoint from a winning or tied set, since their product of weights would then exceed the weight of all coordinates (all \(a_i\ge1\)). Tied selected sets meet at the fixed coordinate. The resulting family is nonempty, excludes the empty support, and takes exactly one best side from every complementary pair.

## Sufficiency as actual boards

For each selected support take *every* conductor with that support. At a fixed prime \(p_i\) and exponent \(e\), assign disjoint opposite pairs of nonzero digits of \(\mathbb Z/p_i\) to each selected conductor having that exponent there. Its local function lives in the zero parent fibre modulo \(p_i^{e-1}\): place the chosen pair(s) at \(\pm b p_i^{e-1}\) modulo \(p_i^e\). Make exactly one active coordinate odd, assigning opposite signs on one pair. At every other active coordinate make the local function even with zero sum: use two pairs, one with value \(+1\), the other with \(-1\). The stipulated prime size provides at least two pairs per possible conductor at each \(i,e\). Every local function has zero sum over every parent fibre, hence its Fourier support lies on the primitive \(p_i^e\) characters. Tensor these functions and take constants on unused coordinates. Each resulting pure conductor packet is odd with values \(0,\pm1\).

At a shared prime, unequal exponents force different valuations \(e-1\); equal exponents use disjoint assigned digits. Since chosen supports meet, the final spatial packets are disjoint. Add the marked zero and take the positive coefficients of each signed packet sum. The resulting indicator and its reflection have the prescribed antisymmetric part and a common folded part. All sign choices therefore give the same pair histogram as well. Each board is distinct; reflection reverses all signs with no fixed board.

For \((a_1,a_2,a_3)=(2,2,2)\) the winning supports are the three pairs and the triple, giving \(4+4+4+8=20\). The mandatory-prime construction instead gives \(2(1+2)^2=18\). The small square-free witness below uses only 385 sites: the four supports share 11, and four opposite pairs modulo 11 gate them. Even zero-sum functions on 5 and 7 complete the four packets.

## Exact replay

```js
const N=385, subsets=[[],[5],[7],[5,7]];
function packet(j,x) {
  const a=x%11;
  const root=a===j+1?1:a===11-j-1?-1:0;
  return subsets[j].reduce((v,p)=>{
    const b=x%p;return v*(b===1||b===p-1?1:b===2||b===p-2?-1:0);
  },root);
}
function compare(a,b) {return a.every((v,i)=>v===b[i]);}
let data, key=new Set();
for(let m=0;m<16;m++){
  const F=Array.from({length:N},(_,x)=>Number(x===0||subsets.reduce((v,_,j)=>v+((m>>j&1)?-1:1)*packet(j,x),0)>0));
  const fold=F.map((v,x)=>v+F[(N-x)%N]);
  const pair=F.map((_,k)=>F.reduce((a,v,x)=>a+v*F[(x+k)%N],0));
  if(data&&(!compare(data[0],fold)||!compare(data[1],pair)))throw [m];
  data=[fold,pair];key.add(F.join(""));
}
if(key.size!==16)throw Error("duplicate board");
console.log("16 equal-data boards on 385");
const r=3,weights=[0,2,2,4,2,4,4,8];
let best=0;
for(let mask=1;mask<128;mask++){
  const S=weights.flatMap((w,s)=>s&&((mask>>(s-1))&1)?[s]:[]);
  if(S.every(s=>S.every(t=>s&t)))best=Math.max(best,S.reduce((t,s)=>t+weights[s],0));
}
if(best!==20)throw [r,best];
console.log("weighted optimum",best);
```
