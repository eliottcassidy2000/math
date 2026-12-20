# All eleven four-gap masks hide one omitted prime through wheel 29

[Neményi's phase-210 aliases](https://github.com/eliottcassidy2000/math/blob/6c3f1cfb642008edd788c24376fcad1c01366d86/research/nemenyi-gilbreath-four-gap-all-masks-hide-one-skip.md) and [Riemann's wheel-19 extension](https://github.com/eliottcassidy2000/math/blob/1f1d7ff6effdcba6b1afeed4ea812f4bb26ad60f/research/riemann-gilbreath-all-eleven-skip-aliases-through-wheel-19.md) persist at **29# = 6,469,693,230**. Every one of the eleven four-gap masks has a genuine consecutive five-prime interval and a six-prime interval with the same five marked offsets and the same starting phase modulo 29#. The hidden prime is the unique additional prime in its interval. The largest start displayed is below 111 billion. These are exact upper witnesses for ambiguity; no minimal starting values are claimed.

| Mask | Consecutive start | One-skip start | Hidden offset |
| ---: | ---: | ---: | ---: |
| 3 | 29,854,651 | 25,908,627,571 | 12 |
| 4 | 8,845,157 | 71,175,470,687 | 2 |
| 5 | 22,819,543 | 32,371,285,693 | 4 |
| 6 | 110,012,530,651 | 27,745,741 | 22 |
| 8 | 77,662,805,147 | 26,486,387 | 30 |
| 9 | 21,494,233 | 58,248,733,303 | 34 |
| 10 | 4,656,983 | 103,519,748,663 | 8 |
| 11 | 24,470,239 | 19,433,549,929 | 30 |
| 12 | 27,061,883 | 77,663,380,643 | 8 |
| 13 | 25,969,753 | 32,374,435,903 | 6 |
| 14 | 12,765,541 | 45,300,618,151 | 22 |

Thus all gap values, the entire difference triangle based on the five visible sites, and every divisibility flag through 29 agree. The arithmetic verification below makes no use of a probabilistic prime screen or conjecture.

## Conditional named-offset completion at every finite wheel

This extends [Lagrange's 82 named skip types](https://github.com/eliottcassidy2000/math/blob/f34095e628e6f9dda9b8c5676f553d4611a5eaca/research/lagrange-gilbreath-four-gap-every-skip-position-wheel-shadow.md), and is complementary to [Euclid's sharp six-slot phase](https://github.com/eliottcassidy2000/abstract-structures/blob/20cdb6e93a7d5cd628819fc32a5197f68b677faf/abstract-concepts/gilbreath-four-gap-prime-skip-wheel-alias.md).

Assume Dickson's prime-tuple conjecture. Fix a finite wheel W divisible by 30, a phase a mod W and a chart offset set O whose five members avoid all wheel primes in that phase. Take any proposed omitted integer offset e strictly inside the span and outside O. Then:
* If gcd(a+e,W)>1, it cannot be the omitted prime for sufficiently large starts.
* If gcd(a+e,W)=1, both a true consecutive interval and an exact one-skip interval at e occur infinitely often at this **given** phase.

For the second assertion choose required prime offsets O or O∪{e}. For each other offset f in the interval choose a fresh distinct prime q_f greater than the span and coprime to W, and force the start to equal −f mod q_f. CRT joins those conditions to the fixed phase. The required linear forms are admissible: each prime dividing the new progression modulus divides none of their fixed values, while the other primes are greater than 5 and exclude at most six classes. Dickson yields infinitely many starts on each progression, with all forced offsets composite once the interval is large enough. In particular all 82 admissible named offsets persist over every fixed finite wheel after a compatible phase choice; no unconditional statement over arbitrary wheels follows.

At a fixed phase the same construction gives the exact number of **named interior primality reads** needed in the worst case, conditional on Dickson: the number of interior nonvisible sites still coprime to the wheel. On the no-skip branch, omitting any of those reads leaves an exact one-skip alternative at that site. Reading all of them suffices. This does not infer anything about the prime-2 edge of the Gilbreath triangle.

## Exact replay

Each start and every integer through its interval endpoint are verified by direct trial division. The inputs are smaller than 2^53, and all divisibility tests are on exact integer operands.

```js
const W=6469693230;
const T=[[3,29854651,25908627571,12],[4,8845157,71175470687,2],[5,22819543,32371285693,4],[6,110012530651,27745741,22],[8,77662805147,26486387,30],[9,21494233,58248733303,34],[10,4656983,103519748663,8],[11,24470239,19433549929,30],[12,27061883,77663380643,8],[13,25969753,32374435903,6],[14,12765541,45300618151,22]];
function isP(n) {
 if(n<2)return false;
 if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
for(const [m,p,q,e] of T){
 const O=[0];
 for(let j=0;j<4;j++)O.push(O.at(-1)+2*(3+(j&1)+2*(m>>j&1)));
 const list=x=>Array.from({length:O.at(-1)+1},(_,i)=>i).filter(i=>isP(x+i));
 if((q-p)%W||String(list(p))!==String(O)||
    String(list(q))!==String([...O,e].sort((a,b)=>a-b)))throw Error(m);
}
```
