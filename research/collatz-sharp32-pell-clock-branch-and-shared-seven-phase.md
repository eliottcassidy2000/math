# Two distinct losses of independence in the sharp square-join Pell clock

For the [sharp length-32 tape pair](https://github.com/eliottcassidy2000/math/blob/5593eaf8d5f76246eb78f2c93e02a8ba526f970a/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md), the prior [19/41/641 rectangle](https://github.com/eliottcassidy2000/math/blob/1926f97f37032d56666c1828c339107a55852c47/research/collatz-paired-seam-full-height-census-and-cost.md) is exact, but not an automatic consequence of the moduli being coprime. Here are two explicit failures: a parity bit locks 5 and 7, and a shared seven-phase clock locks 29 and 41 even after that bit is given.

The seed coordinate B=n+5 satisfies B=(8Jv²+K)/P, with P=14755320499, J=3486784401 and K=92064214136. In the [signed census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md), positive v is obtained exactly once from u+v√6=(1+√6)U^e for a signed integer e, with U=5+2√6. Keep the exponent modulo any requested clock order until the last step, and only then read B.

## The two losses on every rung k≥7

* The two individually attainable residue sets at 5 and 7 are {1,2} and {2,5}. Their product has four cells, but only (1,5) and (2,2) occur. The former corresponds to even e, the latter to odd e.
* Still fixing this parity, the four attainable B residues at 29 and seven at 41 do **not** give 28 independent cells. Exactly seven pairs occur, one for each residue at 41:

| B mod 41 | 3 | 6 | 24 | 26 | 31 | 33 | 39 |
|---|---|---|---|---|---|---|---|
| B mod 29, odd e | 27 | 23 | 26 | 23 | 26 | 15 | 27 |
| B mod 29, even e | 0 | 4 | 1 | 4 | 1 | 12 | 0 |

Every cell in the combined four-clock table occurs infinitely often and takes precisely 1/14 of the actual logarithmic leading term on each rung. At 29, within either parity, three addresses have weight 2/7 and one has weight 1/7. The clock-29 row is not merely a lost parity bit: after the parity is known, B mod 41 still determines it.

## Proof and replay

Modulo 32, the dyadic square criterion is v²=1, since B is divisible by 2^21. The eight exponent classes give v²=1,17,25,25,17,1,9,9, respectively. Hence even e has e=0 mod 8, odd e has e=5 mod 8. Each of the four odd-prime phases in the signed census has e=1 mod 3. Thus e=4 mod 12 if even, and e=1 mod 12 if odd. Neither class depends on k.

From the initial state (u,v)=(1,1), iterate (5u+12v,2u+5v) at the four primes. Their exact periods are 4,8,28,42 in order 5,7,29,41. Therefore in the two parity cases the joint board at 29 and 41 is determined by e mod 84, with e=4 or 1 mod 12. The period T_k of the exact census has gcd(T_k,84)=12 (its prime factors are 2,3,1523,1614721). Consequently every one of the seven remaining classes mod 84 appears in each admissible exponent class of its parity, exactly once mod 7T_k. There are two base classes per parity. The square and first-meeting certificates already hold on these genuine seed classes. Counting their exponents in the height interval gives the stated fractions.

```js
const P=14755320499, J=3486784401, K=92064214136;
function board(p){
 let a=[],u=1,v=1, inv=1;
 while((P%p)*inv%p!==1) inv++;
 do {
  a.push(((8*(J%p)*v*v+K%p)*inv)%p);
  [u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];
 } while(u!==1 || v!==1);
 return a;
}
const A=[5,7,29,41].map(board);
if(String(A.map(a=>a.length))!=="4,8,28,42")throw Error("period");
for(const [s,w] of [[1,[[2,2,27,3],[2,2,23,6],[2,2,26,24],[2,2,23,26],[2,2,26,31],[2,2,15,33],[2,2,27,39]]],
                     [4,[[1,5,0,3],[1,5,4,6],[1,5,1,24],[1,5,4,26],[1,5,1,31],[1,5,12,33],[1,5,0,39]]]]){
 const rows=Array.from({length:7},(_,j)=>A.map(a=>a[(s+12*j)%a.length])).sort((a,b)=>a[3]-b[3]);
 if(JSON.stringify(rows)!==JSON.stringify(w))throw Error("joint board");
}
```

The general finite comparison is a CRT fiber product on **exponent classes**, with weights equal to the number of classes in each fiber. A product of projected seed cells is valid only when the underlying exponent constraints allow it. This is a different statement from local solvability of the two square equations at each prime.
