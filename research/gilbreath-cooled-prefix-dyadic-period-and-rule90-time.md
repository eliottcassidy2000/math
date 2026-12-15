# Dyadic stabilization and a Rule 90 cooling deadline for an anchored prefix

The [finite genuine-prefix cooling argument](https://github.com/eliottcassidy2000/each-problem/blob/716f5b1cb57a656a7d80127c988206bf68db252b/gilbreath/anchored-moment-alias-keeps-genuine-prime-prefix.md) eventually bounds the strip by its persistent rightmost entry d. The [two-unit splice](https://github.com/eliottcassidy2000/each-problem/blob/e7d1b38f8c8e197b9b2ebab1b7318bbc47e22d08/gilbreath/moment-alias-preserves-arbitrary-consecutive-prime-prefix.md) can force d=2 after any genuine prefix. Here is a quantitative stop rule for the late edit, and a phase theorem for arbitrary d.

Consider a strip of s nonnegative integer entries x_0,...,x_(s-1)=d at the first row that has zeros to its right. Evolve by x_i→|x_i−x_(i+1)|, with terminal value d persistent. Let M be the maximum of that row, so it never rises.

## Any even d: the cooled dyadic phase is eventually exact

For any d≥0, each coordinate becomes eventually periodic with a period dividing 2^(s−1−i). If its neighbor already has period P, strobe that coordinate every P rows. One strobe is an integer map of [0,M] with Lipschitz constant one. On its eventual finite cycle the map is an isometry: the distances between two points of the cycle are nonincreasing over a full turn and return to their original values. An isometry of a finite subset of the real line either fixes the two endpoints or interchanges them, and is determined by those values. Hence the strobe cycle has length at most two. The strobe enters a cycle within M+1 iterations, giving a bound of (M+1)(2^(s−1)−1) rows from the initial strip for the whole triangular system. This works even without a claim about small d. In particular for an anchored ramp the apex at sufficiently large dyadic row depths is one fixed integer, determined by the marked phase, not just an unspecified number <=d.

## A persistent 2: the larger entries cool in polynomial time

Assume the strip has odd leftmost entry and even others, as happens in the gap tableau anchored at 2; the absolute-difference update preserves this parity shape. Once an even suffix has entered {0,2}, divide it by 2. Its future is precisely the one-sided XOR update (a staggered Rule 90), with terminal 1. At distance k from the right edge the time series is
```
b(t) = ∑_(0≤j≤k) c_j binom(t,j) mod 2,   c_k=1.
```
Let P_k be the smallest power of two >=k+1. The series is P_k-periodic. In every full period at least P_k/2^popcount(k) entries equal 1, and this is sharp over initial suffix states. Indeed Lucas parity identifies binom(t,j) with the Boolean monomial containing the bits of j. If the highest time bit is absent from k the function just repeats on the two half-periods. Otherwise, writing it as g plus the highest bit times h, each input where h=1 gives one 1 in the two halves. Induct on the bits of k; the single monomial binom(t,k) attains the bound. The exact phase count makes the usual qualitative “positive infinitely often” argument effective.

For the coordinate immediately to its left, every such 1 subtracts 2 as long as the coordinate is above 2. It needs at most U=ceil(max(M−2,0)/2) subtractions, and once <=2 it stays there. Therefore the total number of additional rows needed to force left apex 1 is at most
```
∑_(k=0)^(s−2) P_k ceil(U / (P_k/2^popcount(k))).
```
In particular it is O(M s^log₂3 + s²), since ∑_(k<2^a)2^popcount(k)=3^a. The bound applies at every row past that deadline, not just dyadic rows. The even suffix after cooling has period exactly the smallest power of two >=s−1 if s>=2: its leftmost bit has top binomial coefficient 1 and its two half-periods differ. The actual leading odd entry is simply 1 throughout.

This is an exact use of the [Lucas carry / binomial cube viewpoint](https://github.com/eliottcassidy2000/math/blob/e8a1fac0eded55db6604575fa9670fa4883cda4d/01-canon/theorems/THM-4711-legendre-wronskian-and-binomial-cube-lucas-carry-divisibility.md): one named final bit controls an exact minimum density of nonzero values, which then forces an integer height bound. The suffix remains synthetic; no claim about actual consecutive-prime cooling is made.

The replay tests 65,535 binary suffix settings for sharp minimum occupation and 1,600 integer strips for the deadline.

```js

function rule(t,k){return (t&k)===k?1:0;}
let tests=0;
for(let k=0;k<=15;k++){
 const P=2**Math.ceil(Math.log2(k+1)),bitcount=k.toString(2).replaceAll('0','').length;
 let best=P;
 const b=Array.from({length:k+1},(_,j)=>Array.from({length:P},(_,t)=>rule(t,j)).reduce((s,v,t)=>s+(v<<t),0));
 for(let lower=0;lower<2**k;lower++){
  let w=b[k];for(let j=0;j<k;j++)if(lower>>j&1)w^=b[j];
  const pop=w.toString(2).replaceAll('0','').length;
  best=Math.min(pop,best);tests++;
 }
 if(best!==P/2**bitcount)throw Error('weight');
}
let seed=30283; const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
let max=0;
for(let r=0;r<1600;r++){
 const s=2+rand(63),row=Array.from({length:s},(_,i)=>i===s-1?2:(i===0?1:0)+2*rand(120)),M=Math.max(...row);
 let bound=0;for(let k=0;k<s-1;k++){const P=2**Math.ceil(Math.log2(k+1)),pop=k.toString(2).replaceAll('0','').length;
 const w=P/2**pop;bound+=P*Math.ceil(Math.ceil(Math.max(M-2,0)/2)/w);}
 let t=0;while(row.some(x=>x>2)){for(let i=0;i<s-1;i++)row[i]=Math.abs(row[i]-row[i+1]);if(++t>bound)throw Error('cooling bound');}
 if(row[0]!==1)throw Error('parity');max=Math.max(max,t);tests++;
}
console.log([tests,max]);
```
