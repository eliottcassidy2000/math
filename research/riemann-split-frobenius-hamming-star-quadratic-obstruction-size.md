# High-order split-Frobenius obstructions need quadratically many coordinates

Use the [common-star criterion](https://github.com/eliottcassidy2000/math/blob/1cc2a2cf7c508ae80404b1f845d271969d8e52c1/research/hardy-split-frobenius-hamming-stars-unbounded-compatibility-obstructions.md) for k two-block congruences. A support C in the binary k-cube realizes the boundary of the commuting-choice simplex if every k−1 directions have a common star, but all k do not. The [weight one/two construction](https://github.com/eliottcassidy2000/math/blob/a34e8e5c5348288929ad82b218882df1eb57461c/research/littlewood-split-frobenius-unbounded-choice-helly-number.md) uses k(k+1)/2 coordinates. Every such obstruction needs at least ceil(k(k−1)/3); the quadratic scale is necessary even when the partial stars overlap.

**Double count.** Choose a named center x_i for the star missing direction i. They are all distinct, since otherwise two different omitted directions would give one full star. Each of the k centers has exactly k−1 neighbors in C. For y∈C let a(y) be the number of these centers adjacent to y. Then sum a=k(k−1). Any two distinct cube vertices share at most two neighbors (exactly two at distance 2 in the full cube and otherwise none), giving sum binomial(a,2)≤2 binomial(k,2)=k(k−1). Therefore sum a²≤3k(k−1). Cauchy–Schwarz proves the lower bound. Repeated bit patterns cannot improve the coordinate count, since the star criterion is on the distinct patterns.

**Small exact values.** For k=3,4,5,6, the minima are respectively 5,10,13,21. The first five-prime example has support mask hex 4d4d9d, with bit positions naming the binary patterns in numeric order. Translate the missing-direction-zero center to the origin; choose one center of each remaining direction, taking the union of required stars. Whenever the current union already contains a star for the next direction, no addition for that direction is needed. Prune any union containing a full star or not improving the best known size. This is exhaustive: for any admissible support, one can choose all the stars inside that support, and unnecessary extra vertices can be discarded. The verifier starts at the general weight-one/two upper bound and permits equality only through that known valid construction.

```js
const out=[];
for(let k=3;k<=6;k++){
 const N=1<<k,e=Array.from({length:N},(_,x)=>1n<<BigInt(x));
 const star=Array.from({length:k},(_,i)=>e.map((v,x)=>{
   for(let j=0;j<k;j++)if(j!==i)v|=e[x^(1<<j)];return v
 }));
 const full=e.map((_,x)=>e[x^1]|star[0][x]);
 let best=k*(k+1)/2;const memo=new Set();
 function search(i,U){
   let n=0;for(let u=U;u;u&=u-1n)if(++n>=best)return;
   if(full.some(s=>(s&U)===s))return;
   if(i===k){best=n;return}
   const key=i+":"+U;if(memo.has(key))return;memo.add(key);
   if(star[i].some(s=>(s&U)===s)){search(i+1,U);return}
   for(const s of star[i])search(i+1,U|s);
 }
 search(1,star[0][0]);out.push(best);
}
if(out.join()!= "5,10,13,21")throw Error(out);
```

The support's selected star centers are like named witnesses in the [tournament common-mark atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). Here the dimension loss comes not from pairwise incompatibility but from the limited overlap of pairs of center neighborhoods; it applies only to the split-order two-block model.
