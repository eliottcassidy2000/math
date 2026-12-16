# Negative Collatz inverse cost: an entropy barrier to uniform subexponential growth

The [exact first-spill reduction](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md) isolates the least-cost negative preimages of the *fixed* shadow −2. The [15-odd block](https://github.com/eliottcassidy2000/math/blob/7bb55ea9d58ef64f0fd213fac562e9ff812b62e9/research/collatz-negative-shadow-15-block-uniform-upper-bound.md) gives the universal upper cost 7h/3+O(1). There is a separate rigorous barrier to improving this uniformly all the way to height-neutral cost.

From a ternary-unit magnitude N, an odd inverse with a−1 intervening even inversions is N↦(2^a N+1)/3, a≥1. Fix h odd inversions and count cost as total J=sum a. For any prescribed exponent word, its endpoint is (2^J N+C)/3^h. Integrality at the end forces every earlier odd inverse to be legal, by the nested denominators and invertibility of 2 modulo 3. Exactly one class modulo 3^h works; it is a unit class by the first branch. Modulo 3^(h+1) that class has three lifts, and exactly **two** end at a ternary unit, since the top digit moves the endpoint by a unit. Thus each word covers exactly two of the 2·3^h unit classes. There are binom(L,h) words of total cost at most L. Even with the best choice of word per root,
```
fraction of ternary unit classes admitting cost ≤L and a unit endpoint
    ≤ binom(L,h) / 3^h.
```
Without the terminal-unit promise, multiply the right side by 3/2. Prescribing any additional clock coprime to 3 (e.g. dyadic or mod 19, 41 or 641) preserves these exact fractions on full CRT periods.

For a concrete rational bound put L=floor(8h/5). The binomial estimate from evaluating (1+z)^L at z=5/3 gives
```
binom(L,h)/3^h ≤ (8^8/(5^5·3^8))^(h/5),   8^8 < 5^5·3^8.
```
But 8/5 is strictly above log₂3 since 2^8>3^5. So almost every root **at this finite residue scale** needs a reverse branch whose height grows by a factor at least (2^(8/5)/3)^h: the constant C is positive and cannot undo the coefficient. More generally if ρ log ρ−(ρ−1) log(ρ−1)<log 3, the low-cost fraction decays exponentially. Equality defines ρ≈1.64179412, giving the entropy lower bound on the universal asymptotic cost per odd inverse. The worst block costs form a subadditive sequence because a unit endpoint can start the next optimized block, so their asymptotic rate exists and lies between ρ and 7/3. The same exponentially summable estimate gives the lower rate for Haar-almost every 3-adic unit by Borel–Cantelli. **Neither statement proves an exponential rate at the named integer root 2**, which could lie on an exceptional sequence of residue cylinders at every depth. An argument for the first spill must keep that root, not just use the distribution of typical ternary addresses.

At h=13 the full residue calculation finds 107,697 of 3,188,646 unit classes that can finish at a unit within 20 shortcuts, versus the bound 155,040. The named root 2 needs 27 with a unit endpoint. The amount of available ternary information is thirteen consumed digits and one terminal guard, not a count of modular phases elsewhere on the orbit.

## Replay

Each row takes the minimum over its first exponent. A legal exponent followed by itself plus two changes the new residue to a different class mod 3, so some choice with a≤4 retains a unit; hence the previous worst cost plus four is always an admissible cap. At this finite length every product used before reduction is exactly representable.

```js
let row=new Uint8Array([255,0,0]), oldWorst=0;
for(let h=1;h<=13;h++){
 const m=3*row.length,next=new Uint8Array(m),p=[1];let worst=0,nw=0,ex=0,cap=oldWorst+4;
 for(let i=1;i<=cap;i++)p.push(2*p.at(-1)%m);
 next.fill(255);
 for(let r=1;r<m;r++)if(r%3){
  let best=cap;
  for(let a=r%3===1?1:2;a+h-1<=best;a+=2){
   const y=((p[a]*r+1)%m)/3;
   const v=a+row[y];if(v<best)best=v;
  }
  next[r]=best;
  if(best>worst){worst=best;nw=1;ex=r;}else if(best===worst)nw++;
 }
 if(h===13){let c=0;for(let r=1;r<m;r++)if(r%3&&next[r]<=20)c++;if([c,next[2],2*m/3].join()!=="107697,27,3188646")throw [h,c,next[2]];}row=next;oldWorst=worst;
}
```
