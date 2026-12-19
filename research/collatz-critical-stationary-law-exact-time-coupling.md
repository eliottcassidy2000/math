# Exact-time Collatz inverse trees converge in ternary projection to the critical stationary law

Let nu be normalized Haar on the 3-adic units. Let U_n(y) be the number of inverse histories made entirely of unit-to-unit accelerated odd branches, of total shortcut cost exactly n, rooted at y. These are full histories, including possible cycle traversals, not first-hit counts at a marked cycle point. The quantity U_n is locally constant and can also be read on actual positive odd targets. For n>=1 the probability measure
```
rho_n(dy) = 4 (3/4)^n U_n(y) nu(dy)
```
satisfies the following all-precision estimate, where mu is [Euler's critical stationary law](https://github.com/eliottcassidy2000/math/blob/1d9a569124a13b46cb55b44e8ecc2ee91e82ddd5/research/euler-collatz-critical-stationary-measure.md):
```
TV(rho_n mod 3^k, mu mod 3^k) <= P(Bin(n-1,1/4) < k).
```
In particular the finite-cylinder density at precision k is the limit of exact-time normalized branch counts averaged on that cylinder. The measure is in the target variable y, not the distribution of first-hit seeds and not a uniform pointwise estimate at y=1.

## Proof: force the final mark, not the earlier marks

Write S_a(z)=(3z+1)/2^a. For a composition a_1+...+a_r=n, the pushforward of nu under S_(a_1)...S_(a_r) has density 3^r on its image and zero outside. Its image is exactly the event that the marked inverse history is admissible. A weight 4(3/4)^n 3^(-r) on the composition therefore produces the stated density after summation over all compositions.

To generate that composition, flip independent Bernoulli(1/4) marks at positions 1 through n-1 and force one success at n. Use the successive gaps between successes, starting at position zero. The probability of a composition with r gaps is (1/4)^(r-1)(3/4)^(n-r), which is precisely 4(3/4)^n 3^(-r). This also proves normalization and the exact average identity integral U_n dnu=(4/3)^n/4.

For mu use the same infinite Bernoulli tape without forcing the mark at n. The gap distribution is (3/4)^a/3. If the common unforced prefix through n-1 has at least k marks, the two outer compositions agree in their first k maps. Each map contracts 3-adic distance by a factor 1/3, so the outputs agree mod 3^k for all remaining tails. This is a coupling proof of the inequality. For example, for k<=theta n with any fixed theta<1/4, the right side decays exponentially in n. At fixed k it is O_k(n^(k-1)(3/4)^n). This does not assert any relative error on individual cylinders at rapidly increasing precision.

A necessary test follows: if every odd unit target has U_n(y)<=C(4/3)^n with the same C at all n, then every stationary cylinder has density ratio <=4C. The same conclusion follows from a uniform bound on finite first-hit inverse counts away from cycles, since for each finite n and each residue class there are only finitely many possible targets that return to themselves at time <=n. For each candidate parity word the return equation has slope 3^r/2^j !=1; hence it supplies at most one target. This necessity is for a *uniform* claim over targets; it does not settle the rate at one root.

## Rigorous interval replay at 14 digits

One does not need to sum a full geometric period separately at each unit. Let w_k be the stationary cylinder masses divided by uniform mass on unit cylinders. Along the cycle y_i=2^i mod 3^k (2 has full order), the discount resolvent gives
```
w_k(y_i) = (3/4)[ F_k(y_(i+1)) + w_k(y_(i+1)) ],
F_k(y) = w_(k-1)((y-1)/3) if y=1 mod 3, and 0 otherwise.
```
The lower-precision read is zero on nonunits. Start k=1 at 6/7 and 8/7 (geometric even/odd probabilities). At each next level run backwards around the cyclic order with 160 extra steps; initialize between 0 and three times the maximum lower-precision weight. Divide and round outwards with fixed scale 2^40, and require every pre-division integer to be within the JS exact integer range. This yields intervals including exact cyclic values, without a convergence assumption on their extrema. At k=14 all 3,188,646 ratios lie in [0.490702238665, 1.734014193245]; the largest enclosing interval has width 67·2^(-40). The finite-precision evidence is not a uniform-in-k proof.

```js
function stationary(K) {
const S=2**40;
let lo=new Float64Array([0,Math.floor(6*S/7),Math.floor(8*S/7)]),hi=new Float64Array([0,Math.ceil(6*S/7),Math.ceil(8*S/7)]);
let out=[];
for(let k=2;k<=K;k++){
const M=3**k,N=2*M/3,c=new Int32Array(N);
for(let i=0,y=1;i<N;i++,y=2*y%M)c[i]=y;
const l=new Float64Array(M),h=new Float64Array(M);
let max=0;for(const a of hi)max=Math.max(max,a);
let L=0,H=3*max;
for(let i=N+159;i>=0;i--){
const z=c[(i+1)%N],b=z%3===1?(z-1)/3:-1;
const u=3*(L+(b<0?0:lo[b])),v=3*(H+(b<0?0:hi[b]));
if(!Number.isSafeInteger(u)||!Number.isSafeInteger(v))throw Error("unsafe");
L=Math.floor(u/4);H=Math.ceil(v/4);
if(i<N){l[c[i]]=L;h[c[i]]=H;}
}
let minL=Infinity,minH=Infinity,maxL=0,maxH=0,ylo=0,yhi=0,maxWidth=0;
for(let y=1;y<M;y++)if(y%3){
if(h[y]<minH){minH=h[y];ylo=y;}
if(l[y]>maxL){maxL=l[y];yhi=y;}
minL=Math.min(minL,l[y]);maxH=Math.max(maxH,h[y]);maxWidth=Math.max(maxWidth,h[y]-l[y]);
}
out.push({k,min:[minL/S,minH/S],max:[maxL/S,maxH/S],ylo,yhi,maxWidth});
lo=l;hi=h;
}
return out;
}
console.log(stationary(14));
```
