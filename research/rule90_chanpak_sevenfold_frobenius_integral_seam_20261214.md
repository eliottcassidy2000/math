# A Rule 90 bridge from prime parity to a sevenfold marked tournament chart

**Exact finite dictionary, not global descent.** This combines the [prime parity checkpoints](https://github.com/eliottcassidy2000/math/blob/d1ab31813d5fa3196d25978b0bac3f759e67f2d2/research/gilbreath_shared_dyadic_mismatch_checkpoints_20261214.md), the archive's [Chan–Pak collision and cycle-count notes](https://github.com/eliottcassidy2000/math/blob/3abb4070bebe28b08d9b894d6fd93c3f2879278e/05-knowledge/results/chanpak_waves_20261113/README.md), and the [two-prime marked path-carry obstruction](https://github.com/eliottcassidy2000/math/blob/435c283d84887e5ddedc8eaf2db25bd05c28999a/research/chan_pak_paley_two_prime_lift_depth_and_same_chart_failure_20261212.md). Below, p and 7p are chart widths, not asserted Hamilton path counts.

## 1. What the prime tape keeps

Write b_i for the mod-4 bit (p_i−1)/2 of the odd primes and S for spatial shift. Then half-gap parity is (1+S)b; iterated integer absolute difference reduces mod 2 to 1+S. Symmetric Rule 90 is S+S^−1=S^−1(1+S²) in characteristic two. Taking one spatial parity class after compensating for the shift gives exactly the one-sided Pascal difference dynamics, as long as the finite dependency cone does not wrap. Prime gap magnitudes and positive even sibling tolls are not recovered by this map.

## 2. Exact sevenfold seam of the marked count

For any tournament on 7p named slots, put a_j equal to the number of directed Hamilton paths starting at slot j. The polynomial A(z)=Σ a_j z^j encodes those **marked** counts. Its augmentation A(1) is the integer Chan–Pak height. No cyclic automorphism is required to form the read; if one is present, cyclic shifts really relabel its marks. Applying the linear Rule 90 read to A is not a claim that the updated register is again a tournament's path count.

Use commutative rings
```
R = Z[z]/(z^(7p)−1),    B = Z[z]/F,    C = Z[z]/G,
F = z^p−1,              G = 1+z^p+⋯+z^(6p).
```
The p-slot quotient U in B folds the seven coefficients at each residue i mod p into their sum. In C the six coefficients V_(i,t), 0≤t≤5, are the differences a_(i+tp)−a_(i+6p). A pair (U,V) glues in R exactly when
```
U_i ≡ Σ_{t=0}^5 V_(i,t) mod 7   for every i.
```
Then the missing coefficient is the exact integer (U_i−ΣV_(i,t))/7, and the other six are obtained by adding their differences. Thus R is the fiber product of B and C over F₇[z]/F, with precisely p independent mod-7 discrepancies. Nonnegativity, let alone tournament realizability, is a separate test. Modulo 2 the obstruction disappears since 7 is a unit. Modulo 7^a each compatible pair has 7^p preimages: the last coefficient lies in one determined class mod 7^(a−1). One more digit of the difference recovers one more digit of the last coefficient.

Even the same actual Hamilton count on both charts does not identify this seam. At width 21, use the ordered join of a directed triangle and a transitive 18-vertex tournament. Put the triangle on slots (0,1,2) for one board and on (4,1,2) for another. Both have exactly three directed Hamilton paths, one starting at each of their triangle vertices. Take U from the first board and V from the second at p=3. They disagree by (1,−1,0) on the seam. Both local inputs are genuine marked tournament counts, but no integral sevenfold register has the pair. The augmented total cannot see the discrepancy.

## 3. What recurs across scales, and which Frobenius fails

Let L=z+z^−1, the integral linear read. Multiplication by L commutes with the seam map. On the mod-7 seam L is a unit: a common root of z^p−1 and z²+1 in characteristic 7 would have order dividing both the odd number p and 4. Thus a mismatched pair stays mismatched after **any** number of steps. The seam may not be visible in the mod-2 automaton even though it cannot be erased by running the integer read.

For any k≥s≥0, in the Laurent ring before any cyclic quotient,
```
L(z)^(2^k) ≡ L(z^(2^(k−s)))^(2^s)    mod 2^(s+1).
```
Indeed A(z)^2≡A(z²) mod 2 for every integral Laurent polynomial A. Raising congruent expressions to a further dyadic power raises the congruence precision by one per squaring, and successive substitutions telescope down to s. So fixed 2-adic precision has an exact rescaled finite stencil, uniformly at every deeper dyadic time. At precision two (mod 4) and k≥1 it is L(z^(2^k))+2, not just the scaled endpoints. The extra 2 is a first integer carry on the same input, not a change in the two prime parity bits. This is a precise finite meeting of discrete retiming and compatible 2-adic precision, not a continuous flow on actual primes.

There is also a genuinely different prime in the sevenfold chart. The global substitution z↦z^7 acts on R, and descends to B, but **no endomorphism of C/49 lifting its characteristic-seven Frobenius exists**. Modulo 7 its prescribed value on z̄ is z̄^7. Every candidate image modulo 49 is z^7+7u. In C one has G(z^7)=7 because z^(7p)=1. Modulo 7, G=F^6 and F(z^7)=F(z)^7=0 in C/7. Hence G′(z^7)=0 mod 7. Taylor expansion now gives
```
G(z^7+7u) ≡ G(z^7) = 7 (mod 49)
```
for every u. Since C is free over Z this is nonzero. The global Frobenius lift is not contradictory: its value on the fine output factors through the **coarse input**, since substituting z^7 sends F to z^(7p)−1. In other words the glued family supports a global lift even though its fine chart has no independent self-lift. The result is a concrete finite compatibility obstruction, not a construction of an absolute shtuka or a proof of Chan–Pak.

## Replay of the recursion and the split

```js
function powerStencil(n,t,mod){
 let v=Array(n).fill(0);v[0]=1;
 while(t--)v=v.map((_,i)=>(v[(i+n-1)%n]+v[(i+1)%n])%mod);
 return v;
}
function verify(){
 let checks=0;
 for(const p of [3,5,7,11]){
  for(let s=0;s<=5;s++)for(let k=s;k<=9;k++){
   const n=7*p,m=2**(s+1),f=2**(k-s),v=powerStencil(n,2**k,m),w=powerStencil(n,2**s,m);
   const z=Array(n).fill(0);w.forEach((a,i)=>{z[(i*f)%n]=a;});
   if(v.some((a,i)=>a!==z[i]))throw Error("cyclic renormalization");
   checks++;
  }
  const A=Array.from({length:7*p},(_,j)=>(j*j+11*j+3)%37);
  for(let i=0;i<p;i++){
   const a=Array.from({length:7},(_,t)=>A[i+t*p]);
   const V=a.slice(0,6).map(v=>v-a[6]), U=a.reduce((s,x)=>s+x,0);
   if((U-V.reduce((s,x)=>s+x,0))/7!==a[6])throw Error("seam");
  }
 }
 return checks;
}
if(verify()!==180)throw Error("replay count");
```
