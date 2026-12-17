# A mod-thirty Gilbreath delay with a single histogram-preserving swap

[Hadamard's mod-six delay](https://github.com/eliottcassidy2000/math/blob/94acf900ae642912249301e892bdaaac7dbe1054/research/gilbreath-mod-six-wheel-delayed-single-gap-swap.md) preserves the gap histogram and endpoint, but its alternating block eventually hits multiples of 5. The following explicit extension survives the wheel through 5, with the genuine initial consecutive-prime segment through 31.

For n=24+80k, k≥0, append n alternating gaps 10,20 (start at 10), then 48,18n+42,40. In the edited tape swap the third new gap 10 with the final donor 40. Both tapes have the same full gap histogram, identical endpoints, and identical labels mod 30 at every position. Every label after 31 is coprime to 30. The unedited leading wall stays 1 at every row. The edited wall also stays 1 until gap 18n+42, where it is exactly 3. Thus keeping the histogram and whole mod-thirty address still gives no bound on first-hit delay.

## Right-edge recurrence

For state edge row e and incoming gap g, let fold(e,g) be the list starting with g and continuing by absolute differences with e. Its final entry is the updated wall. For the initial prime prefix the state is (2,4,2,2,2,2,2,2,0,1). Through the first eight alternating appends the wall is 1 on both tapes. In the edited tape the third gap is 40. At n=8 the two rows have the forms below:

    A_n=(20,10,0^(n−2),U),    U=(2,2,2,2,2,2,2,2,2,1);
    B_n=(20,10,0^(n−5),V),    V=(10,0,10,2,6,2,2,2,0,2,0,2,1).

The next gap 10 sends the header to (10,10,0) and the next gap 20 sends (10,10) to (20,10,0). In both phases the header fold reaches zero. Thus one more padding zero is added, while the fixed tail follows D(T)=fold(T,0) with its first entry discarded. Direct sixteen-step checks below show D^16(U)=U and D^16(V)=V, with last entry 1 at every intermediate step. This proves the displayed rows at every n≡8 mod16, including the chosen progression.

Appending 48 gives

    A'=(48,28,18^(n−1),16,14,12,10,8,6,4,2,0,1);
    B'=(48,28,18^(n−4),8,8,2,0,6,4,2,0,0,2,2,0,1).

The next gap y=18n+42 starts by producing y−48,y−76. At the unedited repeated 18 block it descends by 18 to 2, then crosses to 16; at the modified repeated block it reaches 38 still descending. Folding the displayed fixed tails gives 1 and 3 respectively. In the unedited state after y, the entries following y and y−48 are (18n−34,18n−52,…,2), then

    (16,0,14,2,8,0,6,2,0,0,1).

For the donor 40 the first two old entries leave 8. In the long descending run, each consecutive pair (x,x−18) switches 8 and 10. There are n/2−1 such pairs, odd, followed by singleton 2, which restores 8. The final fixed tail takes 8 to 1. This proves the unedited wall through the donor as well.

At all alternating labels the residues are 1 and 11 mod 30. The exit residues after 48, y and donor 40 are 19,13,23 respectively. The edit shifts every label between the third and final appends by 30, and gives zero shift at the common last endpoint. This verifies the wheel on the actual labeled positions, not just the list of gap lengths.

## Exact finite checks used by the induction

```js
const fold=(E,x)=>{const out=[x]; for(const v of E)out.push(x=Math.abs(x-v));return out};
let init=[]; for(const g of [1,2,2,4,2,4,2,4,6,2]) init=fold(init,g);
let a=init,b=init;
const U=[2,2,2,2,2,2,2,2,2,1],V=[10,0,10,2,6,2,2,2,0,2,0,2,1];
for(let j=0;j<8;j++){
 const g=j%2?20:10; a=fold(a,g);b=fold(b,j===2?40:g);
 if(a.at(-1)!==1||b.at(-1)!==1)throw Error(j);
}
const zeros=n=>Array(n).fill(0);
if(String(a)!==String([20,10,...zeros(6),...U])||
   String(b)!==String([20,10,...zeros(3),...V]))throw Error("base");
for(const old of [U,V]){
 let x=old; for(let j=0;j<16;j++){
  x=fold(x,0).slice(1); if(x.at(-1)!==1)throw Error(j);
 }
 if(String(x)!==String(old))throw Error("period");
}
const last=(E,x)=>fold(E,x).at(-1);
if(last([16,14,12,10,8,6,4,2,0,1],16)!==1
 ||last([8,8,2,0,6,4,2,0,0,2,2,0,1],38)!==3
 ||last([16,0,14,2,8,0,6,2,0,0,1],8)!==1)throw Error("exit");
```

## Archive routes

- [Primorial-admissible dyadic predecessor tape](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/research/heraclitus_gilbreath_sparse_dyadic_predecessor_delay_admissible_exact_primorial_20261214.md) has a stronger admissibility statement for a different orientation of the access problem. Here the additional tests are a genuine fixed initial prefix, exact leading walls and histogram-preserving swap.
- [The Collatz 27 hinge](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/05-knowledge/results/collatz_27_erasure_prime_clock_selector_20261208/README.md) distinguishes how many bits are lost from which phases coincide. Here all shifted labels agree in the wheel while the two finite tails carry distinct readings.
- [Twin Goldbach six-wheel prototype](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/07-reflections/twin-goldbach-35-exceptions-the-six-wheel-s516.md) motivates separating a wheel-admissible address from its endpoints being consecutive primes, a distinction deliberately preserved here.

These are synthetic wheel tapes. Even at the start, the appended gap 10 from 31 to 41 skips 37, so the theorem does not compare two continuations of the actual prime sequence. The alternating labels also eventually hit the mod-seven restriction. A higher wheel or genuine gap structure is a distinct next filter, not part of this construction.
