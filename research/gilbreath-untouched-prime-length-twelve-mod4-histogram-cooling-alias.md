# Unedited prime windows lose the first cooling depth even with their mod-4 front and height multiset

Combine [Hardy's mod-4 omission witness](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) with [Littlewood's unedited local witness](https://github.com/eliottcassidy2000/math/blob/2442103b9cfc03285d99d745de1b37faa0f72368/research/littlewood-gilbreath-untouched-window-cooling-alias.md). Here are two blocks of 13 consecutive primes, followed in each case by its actual next prime:

```
421123 421133 421147 421159 421163 421177 421181 421189 421207 421241 421273 421279 421303 | 421313
1415321 1415339 1415341 1415357 1415377 1415387 1415411 1415419 1415441 1415459 1415467 1415473 1415497 | 1415507
```

Make the old front by appending the twelve half-gaps, starting from the empty row, with the newest entry at depth zero. The results, including the thirteenth append, are
```
old A: 12 9 4 8 3 2 1 0 0 1 1 0
old B: 12 9 8 4 3 2 1 0 0 1 1 0
new A:  5 7 2 2 6 3 1 0 0 0 1 0 0
new B:  5 7 2 6 2 1 1 0 0 0 1 0 0
```
The old fronts agree coordinatewise modulo four, have equal hot masks, full multisets of exact heights, first two heights, maximum, and apex. They agree everywhere except for a swap of the 4 and 8. The two actual appended gaps are both 5, and the new front maxima are both 7; even the complete new multisets agree. The first old hot site (height ≥2) whose successor is ≤1 is depth **5** in A and **4** in B. The old parity row, full mod-four row, and old/new multisets therefore cannot replace the ordered predecessor values for this local query.

## Replay

Trial division checks every integer in the two displayed closed intervals. To reconstruct the fronts use:
```js
const append=(a,h)=>{const b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b};
function report(P){
  const g=P.slice(1).map((p,i)=>(p-P[i])/2);
  const a=g.slice(0,-1).reduce(append,[]),b=append(a,g.at(-1));
  return [a,b,a.findIndex((x,i)=>x>=2&&b[i+1]<=1)];
}
```
A search through prime 8,000,000 found these at old width 12; no global minimality claim is made. These are genuine, uninterrupted local windows. They do not start at 2, so they are not a counterexample or proof for the full Gilbreath wall.
