# Every interval cut has an exact zero/nonzero apex witness (conditional on Dickson)

The recent [seven-gap all-cut actual-prime result](https://github.com/eliottcassidy2000/math/blob/c81f4eba9380214bb26c43269c5503d15eec3c88/research/hadamard-gilbreath-seven-gap-all-cuts-no-span-and-free-span.md) distinguishes unequal apices. Combining the open-chamber idea of [Fermat/Weil](https://github.com/eliottcassidy2000/math/blob/ccd134338d6ea05b6e9ba1f907ae68550aff78b2/research/weil-gilbreath-trusted-span-all-length-short-interval-optimum.md) with the archived CRT guard mechanism gives a stronger all-length result: **every cut can distinguish a zero apex from a positive apex**, with any prescribed finite residue moduli retained.

Let L>=2 and let c_0,...,c_L be the indicator of a proper nontrivial cut, complementing to set c_0=0. Put d_i=c_(i+1)-c_i, for 0<=i<L. We construct positive integer half-gap tapes g and h=g+d with apex(g)=0 and apex(h)>0. Their prefix heights differ by c, so their interval reports differ exactly on the cut.

For L=2 take g constant and positive: d_1-d_0 is nonzero because a binary word of length3 with constant increments must be constant. Then h has nonzero apex.

For L>=3 put m=L-2. In the first absolute-difference row (length m+1), prescribe a_i=M(i+1)^(m-1) for 0<=i<=m. All ordinary forward differences through order m-1 are strictly positive, while order m vanishes identically. Choose signs s_i in {±1} so that
```
(-1)^(m-i) s_i (d_(i+1)-d_i) = |d_(i+1)-d_i|.
```
At a zero difference choose either sign. Build the base g from successive signed differences g_(i+1)-g_i=s_i a_i, starting high enough that every g_i and h_i is positive. Choose M>2^(m+2), so the perturbations of all intermediate differences are smaller than the original positive quantities. The base first absolute row is a, and the perturbed row is a_i+s_i(d_(i+1)-d_i). All the intermediate difference rows remain strictly positive prior to the final absolute value. The final base apex is zero, and the perturbed apex is exactly
```
sum_(i=0)^m binom(m,i) |d_(i+1)-d_i| > 0.
```
The strict inequality follows because constant increments in a nontrivial binary cut word of length >=3 are impossible. Thus even the *zero test alone* has a literal indistinguishability pair for every cut in the unrestricted positive-tape model.

## Arithmetic lifting

Scale both tapes by the same positive integer B, divisible by all primes <=L+1 and by all requested residue moduli (including 12). Their apex status and exact cut support survive. For each tape separately take its prime offsets O_i=2B*sum of its first i unscaled half-gaps. Every O_i is zero modulo B. Require the starting prime x≡1 mod 2B. For every unused even offset u in the entire span choose a distinct auxiliary prime q_u greater than the span and not dividing 2B; impose x≡−u mod q_u. None of the wanted offsets is identically divisible by q_u because |O_i−u|<q_u. CRT fixes one progression for x.

The L+1 linear forms x+O_i are admissible: at primes dividing the progression modulus none is forced divisible; at all other primes p>L+1, the number of forbidden residue classes is at most L+1<p. (All smaller primes divide B.) Dickson's conjecture gives infinitely many simultaneous prime values. For sufficiently large x, every unused even offset is composite by its guard and every odd offset is even, so the prime list is genuinely consecutive. Both tapes have precisely the originally requested matching residue data, and their trusted spans agree if c_L=0. This realizes every physical cut as an actual-prime zero/nonzero apex witness conditionally at every length.

Consequently for any fixed interval bank and any finite free residue bank, the conditional actual-prime Hamming distance for deciding **zero versus nonzero** is exactly graph min-cut (with endpoint contraction iff span authenticated), not just for exact apex. The lower bound is elementary: for any two tapes of opposite status the distinct prefix difference labels exhibit a nontrivial level cut on which all answers differ. The upper is the constructed pair. The adversarial distance condition is d>=2t+e+1 for t lies and e erasures. This does not put the windows at prime2 or prove Gilbreath's conjecture. The difference from an arbitrary shape embedding is the marked *zero* apex and preservation of each named physical read.

## Exact unrestricted replay
```js
for(let L=2;L<=11;L++)for(let mask=2;mask<1<<(L+1);mask+=2){
 const d=Array.from({length:L},(_,i)=>((mask>>(i+1))&1)-((mask>>i)&1));
 const apex=g=>{while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0]};
 let g=[0];
 if(L===2)g=[2,2];
 else {
  const m=L-2,M=2**(m+3);
  for(let i=0;i<=m;i++){
   let v=d[i+1]-d[i],s=Math.sign(((-1)**(m-i))*v)||1;
   g.push(g.at(-1)+s*M*(i+1)**(m-1));
  }
  g=g.map(x=>x-Math.min(...g)+2);
 }
 let h=g.map((x,i)=>x+d[i]);
 if(apex(g)!==0||apex(h)<=0||h.some(x=>x<=0))throw Error("cut "+mask);
}
```
The CRT step is an implication, not a computational prime proof. Actual witnesses on bounded panels can be sought with the extra zero-versus-positive restriction rather than arbitrary distinct apices.
