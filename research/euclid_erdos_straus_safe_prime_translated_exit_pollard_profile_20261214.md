# A sharp truncated count of translated Erdős–Straus exits at every multiplicity

Let q=2r+1 be a safe prime with r odd prime. Let D be the exponent subset-sum set of an active divisor box modulo q; exclude the involution as a factor here, and require N≥1 nonsquare copies and M square copies. Write W=N+2M. On the r parity-compatible target phases, define E(t) as the number of **starting divisor residues** d in the box for the translated exit (equivalently |D∩(D+(r+t))| in exponent coordinates, t=log_g p modulo 2r). The phase parity is t≡N mod2 because p≡4x mod q. We do not count individual integer decompositions.

Input: [Riemann's sharp binary hitting count and weighted growth](https://github.com/eliottcassidy2000/math/commit/d323a30b7c7a984a22667810a8e316bcb1eacb54), [the fixed-row dual exit](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb), and [Pollard's truncated Cauchy–Davenport theorem](https://doi.org/10.1112/jlms/s2-8.3.460).

**Theorem.** Put a=min(r,floor((W+1)/2)), b=min(r,ceil((W+1)/2)). All E(t) are even. For any integer h≥1, put j=min(h,a). Then the exact least value over all such boxes of
```
Σ_(compatible t) min(h, E(t)/2)
```
is
```
j min(r,a+b−j).
```
One extremizer works simultaneously at every clipping level: all nonsquares with exponent 1 and all squares with exponent 2. For h=1 this recovers the bound on the number of hit phases. For larger h it measures multiplicity, not merely whether any valid residue pair exists. Equivalently the same extremizer minimizes every increasing concave nonnegative score of E(t)/2 that vanishes at zero, summed over the compatible phases, since on integer arguments such a score is a nonnegative sum of clipping functions and a linear part. If the total is also minimal, this says the interval count vector majorizes the count vector of any other minimum-size-layer box.

## Reduction to one difference convolution

Use the CRT coordinate C_2×C_r and let A,B be the two projected parity layers in C_r. Complementing selected factor copies sends the exponent v to S−v, where S is the sum of the copy exponents; its parity is N.

* If N is even, r+t is odd and shifts between layers. Both A and B are invariant under reflection about the same C_r coordinate of S/2, so the convolution counting A→B for shift u equals that for −u. The total is twice the single convolution B−A at u.
* If N is odd, r+t is even and shifts inside the layers. Complementation identifies the two layers by reflection, making their autocorrelations equal. The total is twice the convolution A−A at u.

In either case the r compatible exponents t project bijectively to the r shift coordinates u. The factor two is exact and comes from the marked complement, not from counting each integer factorization twice.

Each nonidentity nonsquare other than the involution generates C_(2r), so the nonsquare copies alone produce at least min(2r,N+1) points, increasing by at least one at each step until full. Each odd step exchanges layers and preserves both old layers, so the smaller new layer has size at least the larger previous one. It follows that after the odd steps both layers have size at least min(r,ceil(N/2)). For even N, the total lower bound makes the larger at least min(r,N/2+1). Each square step grows each layer by at least one until full. Thus the final layer sizes sorted dominate (a,b), and in the odd case a=b.

Choose subsets of the two layers of exactly sizes a,b in the even case, or one subset of size a in the odd case. Their relevant convolution is pointwise bounded above by the original one; no symmetry of the chosen subsets is required. Pollard, with level j, gives the lower bound j min(r,a+b−j); if h exceeds a, all of the smaller convolution is already counted and the same formula is ab.

For equality the 1/2-exponent box fills the interval [0,W] before reduction. Its parity layers in C_r are arithmetic progressions of common difference 2, sizes a,b including possible saturation. Two intervals of lengths a and b in a cyclic group of prime order attain Pollard's bound simultaneously. Directly, when t≤a+b−r all cells have multiplicity at least t, giving tr. Above that baseline, each further superlevel i has a+b−2i+1 sites until i=min(a,b); this is the ordinary pair of linear flanks after wrapping. Summing gives the formula for each h. This proves the assertion, including the fully saturated case.

This is a worst-case profile for the supplied box and potential phases, not a distribution theorem for p and not a successful-denominator theorem for [Erdős #242](https://www.erdosproblems.com/242).

## Replay
```js
const log=console.log;
function go(r,Wlim){
 const L=2*r, m=(1n<<BigInt(L))-1n, v=[];let checked=0,extrema=0;
 const R=x=>((x%L)+L)%L;
 function confirm(D,n,w,equal=false){
  const S=new Set(D);let mu=[];
  for(let u=1-n%2;u<L;u+=2){const h=D.filter(x=>S.has(R(x+u))).length;if(h%2)throw Error("odd");mu.push(h/2);}
  const a=Math.min(r,Math.floor((w+1)/2)),b=Math.min(r,Math.ceil((w+1)/2));
  for(let t=1;t<=r;t++){
   const k=Math.min(a,t), lower=k*Math.min(r,a+b-k),got=mu.reduce((s,x)=>s+Math.min(t,x),0);
   if(got<lower||(equal&&got!==lower))throw Error("bound "+[r,n,w,t,got,lower]);
  }
 }
 function dfs(j,mask,n,w){
  if(n){confirm(Array.from({length:L},(_,i)=>i).filter(i=>mask>>BigInt(i)&1n),n,w);checked++;}
  for(let x=j;x<r;x++){
   const q=x%2?1:2;if(w+q>Wlim)continue;
   const s=BigInt(x),v=((mask<<s)|(mask>>BigInt(L-x)))&m;
   dfs(x,mask|v,n+x%2,w+q);
  }
 }
 dfs(1,1n,0,0);
 for(let n=1;n<=Wlim;n++)for(let M=0;n+2*M<=Wlim;M++){
  const w=n+2*M;confirm(Array.from({length:Math.min(L,w+1)},(_,i)=>i),n,w,true);extrema++;
 }
 return {checked,extrema};
}
for(const x of [[3,7],[5,9],[11,10]])log([x,go(...x)]);
```
The replay checks 22,368 boxes and 71 simultaneous extremizers over q=7,11,23.
