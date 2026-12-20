# Cap ten needs just 13 and 19; caps eleven and twelve hit a physical wheel gap

[The cap-ten all-prime census](https://github.com/eliottcassidy2000/math/commit/25f980a309869f9e8f61d2356efd7113bbab5cff) gives sharp lane maxima \(45,19,6\). Relative to its starting wheel \(\{3,5,7,11\}\), the **unique** set of additional primes certifying the lane-zero bound is \(\{13,19\}\) in the sense that every certifying set must contain those two primes, and those two suffice. The extra primes \(17,31\) really do appear among violated wheels, but do no indispensable work. A separate streaming replay below gives unconditional upper bounds for half-gap caps 11 and 12, where the starting-wheel graph already has cycles.

## The minimal certificate at cap ten

It is enough to test continuations of length 46: a longer one has such a prefix, and a set of sites that already covers a prime continues to cover it when more sites are appended. Using the [original four-prime replay](https://github.com/eliottcassidy2000/math/blob/25f980a309869f9e8f61d2356efd7113bbab5cff/research/hadamard-gilbreath-cap-ten-sharp-all-prime-wheel-replay.js), replace early rejection at a leaf by recording the full list of primes \(>11\) covered by its offsets. All 616 lane-zero leaves at length 46 gave:

| Covered primes \(>11\) | Leaves |
|---|---:|
| 13 | 160 |
| 19 | 46 |
| 13,19 | 166 |
| 13,17 | 112 |
| 13,17,19 | 76 |
| 17,19 | 12 |
| 13,17,31 | 44 |

Both singleton rows are nonempty, proving minimality relative to the four-prime base. At length 45 the census has four empty lists, and every other leaf is still cut by 13 or 19. With just 13 added the ceiling is 51; with just 19 it is 54 (length 55 all cover 19, but eight length-54 leaves cover 13,17,31 and not 19).

For actual primes, the reduced certificate applies directly to starts above 19. The small starts need a separate check, since a selected prime could equal the wheel prime it hits. From starts \(3,5,7,11,13,17,19\), respectively, the first two values of \(D(a,b,c)=\bigl||a-b|-|b-c|\bigr|\) on consecutive positive integral half-gaps are \((1,0),(0,0),(0,0),(0,0),(0,0),(0,1),(1,0)\), so the required positive multiple-of-three change fails at once. The start at 2 is outside the positive integral half-gap convention.

## Next caps: cut the wheel itself instead of enlarging the word memory

For cap 11 the four-prime continuation graph has a cycle; cap 12 contains the same cycle. But the wheel through 17, of period 255255, has a gap of length 13 between adjacent allowed half-coordinate sites. A path with steps at most 12 cannot cross that gap in any translated copy of the wheel. This cuts the cyclic coordinate into a linear interval of one period. Scan allowed endpoints \(i\) in increasing order and store the best number of transitions ending at each last-three-gap state. For a current triple \((a,b,c)\), its predecessor is \((d,a,b)\) at endpoint \(i-c\). The same lane rule is \(D(d,a,b)\ne D(a,b,c)\) and \(D(d,a,b)\equiv D(a,b,c)\pmod3\), that is, the values are unequal but congruent. The last \(H+1\) endpoint rows suffice; no stored path can skip the forbidden gap.

Here are the exact **wheel** maxima (not all-prime admissibility maxima):
\[
 \begin{array}{c|c|c}
 H & \text{wheel primes} & \text{lane maxima}\\ \hline
 10&3,5,7,11,13&51,19,6\\
 11&3,5,7,11,13,17&329,23,13\\
 12&3,5,7,11,13,17&329,25,13
 \end{array}
\]
The last two lines are therefore unconditional caps for consecutive primes (starts \(\le17\) already checked above). They do not claim that 329 is prime-tuple admissible; any additional primes may still shorten the maximum, as they did at cap ten.

\`\`\`js
function wheel(H, primes) {
 const W=primes.reduce((a,b)=>a*b,1), K=H+1,K3=K**3;
 const good=Uint8Array.from({length:W},(_,i)=>+primes.every(p=>i%p));
 let prior=-1, start=-1, biggest=0;
 for(let i=0;i<2*W;i++)if(good[i%W]){if(prior>=0&&i-prior>biggest){biggest=i-prior;start=i;}prior=i;}
 if(biggest<=H)return {H,W,biggest};
 const goodAt=i=>good[(i%W+W)%W];
 const dp=Array.from({length:K},()=>new Int32Array(K3));for(const t of dp)t.fill(-1);
 const D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)), idx=(a,b,c)=>(a*K+b)*K+c;
 const best=[0,0,0], endpoints=[null,null,null];
 for(let i=start;i<start+W;i++){
 const row=dp[i%K];row.fill(-1);if(!goodAt(i))continue;
 for(let c=1;c<=H;c++)if(goodAt(i-c))for(let b=1;b<=H;b++)if(goodAt(i-c-b))for(let a=1;a<=H;a++)if(goodAt(i-c-b-a)){
  let y=D(a,b,c), z=0, old=dp[(i-c)%K];
  for(let d=1;d<=H;d++){let x=D(d,a,b),prev=old[idx(d,a,b)];if(prev>=0 && x!==y && x%3===y%3)z=Math.max(z,prev+1);}
  row[idx(a,b,c)]=z;
  if(z>best[y%3]){best[y%3]=z;endpoints[y%3]=[i%W,a,b,c];}
 }
 }
 return {H,W,biggest,best,endpoints};
}
console.log(wheel(10,[3,5,7,11,13]).best);
console.log(wheel(11,[3,5,7,11,13,17]).best);
console.log(wheel(12,[3,5,7,11,13,17]).best);
\`\`\`

## Three atlas transfers

- [Two-cover deficit](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) suggests keeping the actual coverage incidence. Here the two singleton witness rows, not prime densities, force the unique minimal set.
- [Physical graph cuts in the thirteen-wheel bank](https://github.com/eliottcassidy2000/math/commit/9458aa4bab40418d098a4f7c77747568b119f0f5) separate local legality from a genuine barrier. The cap-11 cycle disappears when the physical wheel has a gap too large to cross, without adding symbolic gap history.
- [Marked-start grid lock](https://github.com/eliottcassidy2000/math/commit/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f) keeps actual named sites for a congruence comparison. Here forgetting the sites would erase exactly the distinction between the indispensable primes and incidental violations.

Neither the upper bounds nor the minimal certificate prove that the sharp cap-ten words occur as consecutive primes.
