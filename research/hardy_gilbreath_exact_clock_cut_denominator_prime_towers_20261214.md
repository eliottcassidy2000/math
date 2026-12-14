# Exact denominator of a cyclotomic clock cut

[Parmenides's mixed-clock projection](https://github.com/eliottcassidy2000/abstract-structures/blob/bc106d1b96669dbc63175852d7812d054824936a/abstract-concepts/gilbreath-mixed-cyclotomic-clock-integral-projection.md) retains every attained exact multiplicity if every removed order is deep in at least two primes. Here is an exact test for the **averaging map itself**, including the least denominator when the map is not integral.

Let L be the fine period, K divide L, and J be the permitted Fourier orders (a subset of divisors of L containing 1). Average an integer word in this spectrum over the fibers of the reduction mod K. For each prime p dividing L/K, write a=v_p(L), b=v_p(K), and K'=K/p^b. Inspect the vertical towers

    J_m = {j : p^j m lies in J}, for each m dividing K'.

Discard a tower from this inspection if J_m contains no j≤b. For every other tower count its permitted j>b, and let e_p be the largest such count. The least universal multiplier that makes the averaged word integral is

    E = product_(p divides L/K) p^e_p.

In particular an integral cut is exactly one with no tower having both a retained and a removed order at the same surviving prime-to-p order m. A removed order deep at just one prime can therefore be harmless if the tower does not meet the retained palette. If E=1, exact nonnegative cover multiplicities survive as before. E>1 is an obstruction to *this map on individual covers*, not necessarily a change in the multiplicity semigroup. For a single stencil or a shared exact stencil family, take J to be the allowed nonconstant orders, plus 1.

## Proof: the p-tower and the missing cyclotomic factors

Fix p, put M=L/p^a, and use the CRT Z/p^a × Z/M. Work over R=Z_(p)[ζ_M], where M is a unit. This is the ring obtained by allowing rational denominators prime to p and adjoining a primitive Mth root of unity. Take a Fourier transform along Z/M only. The transform and its inverse have coefficients in R, including the inverse factor 1/M. Coarse averaging keeps only characters of order m dividing K' from that axis, and on each surviving character it is precisely p-power fiber averaging. The full coarsening therefore introduces no extra p-denominator in this change of coordinates.

For an m-character, its vector of length p^a has polynomial X of degree <p^a with coefficients in R. The allowed p-orders are exactly J_m. Hence X is divisible by the monic product A_m of Φ_(p^j) over j=0,...,a that are missing from J_m (here Φ_(p^0)=z−1). Indeed it vanishes at each root of that product, and monic division stays in R. The sum on each coarse fiber is the coefficient vector of X mod (z^(p^b)−1); the average then divides by p^(a−b). For j>b one has Φ_(p^j)≡p modulo z^(p^b)−1, because all p terms in its geometric sum reduce to 1. With s=|J_m∩(b,a]| and

    A_low = product of Φ_(p^j) for missing j≤b,

the reduction of A_m is p^(a−b−s) A_low. If there is no retained j, A_low is z^(p^b)−1, so the projected component vanishes. Otherwise p^s clears its denominator. Transforming back gives the stated upper bound at p. A rational number in R is p-integral, since each element of R is integral over the integrally closed ring Z_(p). Combine the p-bounds; no other denominator primes occur in literal averaging.

**Sharpness over nonnegative covers.** Choose a surviving m-tower attaining s and set X=A_m as an integer coefficient vector on Z/p^a. Its average is exactly A_low/p^s; A_low is monic of degree <p^b, so a coordinate has exact denominator p^s. Tensor X with the integer coefficient vector of (z^M−1)/Φ_m on the other axis. That vector has pure order m and has a coordinate equal to 1, since it is monic. It is unchanged by coarse averaging on this other axis. The tensor has only permitted orders, and its projected word still has a coordinate with p-denominator p^s. If it has negative values, adding a large integer constant makes it nonnegative without changing any fractional part. For a stencil palette such a word gives an exact cover because convolution kills every permitted nonconstant mode. This proves sharpness for each prime separately, and hence minimality of E.

## Two six-clock tests

- The binary motif 1+z²+z⁴+z⁵+z⁸ has only the cyclotomic factor Φ_6 (enumeration below). Cut L=6 to K=3. For p=2 the order-6 mode is deep only at 2, but its tower has no retained order 3; the average is integral. Counts are exactly the multiples of 5, and the coarse constant words suffice.
- For the binary motif 1+z²+z⁴=Φ_3Φ_6 use the same cut. The 2-tower over m=3 now has both levels; E=2. Take the integer CRT word equal to 1 everywhere, plus the 3-phase profile (1,−1,0) only at even 2-phase. Its average is (3/2,1/2,1), but its multiplicity is 3 and a coarse constant attains it too. In fact the two semigroups both contain every nonnegative integer, since the period-three motif visits all three classes.

This separates actual integral projection, junction-tree splitting by positive functions, and exact multiplicity semigroup equality. It does not bound inexact covers or the prime-gap array.

## Replay

The global oracle uses a different computation: every full integer word is a multiple of the monic missing-factor product A in Z[z]. Its reduction mod z^K−1 generates the entire image of the cyclic fiber-sum map (monomial shifts suffice). Divide K-period fiber sums by L/K: the least universal denominator is (L/K) divided by its gcd with all coefficients of the reduced A. Compare this oracle to the tower formula for all allowed palettes and cuts through L=90 (125,233 cases). Check the 864 example and both six-clock cases; exclude any extra factors in the first binary example by the bound d≤2φ(d)²≤128.

```js
const trim=a=>{while(a.length&&a.at(-1)===0n)a.pop();return a;};
const mul=(a,b)=>{const z=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=x*y));return trim(z)};
const div=(a,b)=>{a=[...a];const q=Array(a.length-b.length+1).fill(0n);
 for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];b.forEach((x,j)=>a[i+j]-=q[i]*x)}
 if(trim(a).length)throw Error("nonexact");return trim(q)};
const ds=L=>Array.from({length:L},(_,i)=>i+1).filter(i=>L%i===0);
const prime=p=>p>1&&ds(p).length===2;
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const phi=[[]];
for(let L=1;L<=128;L++){
 let a=Array(L+1).fill(0n);a[0]=-1n;a[L]=1n;for(let d of ds(L).slice(0,-1))a=div(a,phi[d]);phi.push(a)
}
function predict(L,K,J){
 let E=1n;for(let p of ds(L/K).filter(prime)){
  let M=L,F=K,b=0;while(M%p===0)M/=p;while(F%p===0){F/=p;b++}
  let best=0;for(let m of ds(F)){
   let lo=false,hi=0;for(let q=1,j=0;L%(q*m)===0;q*=p,j++)if(J.has(q*m))j<=b?lo=true:hi++;
   if(lo)best=Math.max(best,hi);
  } E*=BigInt(p)**BigInt(best);
 } return E;
}
function oracle(L,K,A){
 const V=Array(K).fill(0n);A.forEach((v,i)=>V[i%K]+=v);
 const N=BigInt(L/K);
 return N/V.reduce(gcd,N)
}
let checks=0;
for(let L=1;L<=90;L++){
 const D=ds(L),D1=D.slice(1);
 for(let mask=0;mask<1<<D1.length;mask++){
  const J=new Set([1,...D1.filter((d,i)=>(mask>>i)&1)]);
  const A=D.filter(d=>!J.has(d)).reduce((a,d)=>mul(a,phi[d]),[1n]);
  for(let K of D){if(predict(L,K,J)!==oracle(L,K,A))throw Error([L,K,[...J]]);checks++;}
 }
}
if(predict(864,18,new Set([1,2,9,864]))!==1n||predict(6,3,new Set([1,3,6]))!==2n||predict(6,3,new Set([1,6]))!==1n)throw Error("fixtures");
const fixture=[1n,0n,1n,0n,1n,1n,0n,0n,1n], factors=[];
for(let j=1;j<=128;j++)if(phi[j].length<=fixture.length){
 try{div(fixture,phi[j]);factors.push(j)}catch{}
}
if(factors.join()!=="6")throw Error(factors);
console.log(checks);
```
