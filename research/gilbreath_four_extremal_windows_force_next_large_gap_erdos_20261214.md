# Four extremal Gilbreath windows force a nearby prime gap of at least 22

**PROVED for actual occurrences above 23.** Each of the [four marked depth-37 templates](https://github.com/eliottcassidy2000/math/commit/bce39ebf56e6784a3f7634c6b58244ecf55bd302) forces a later consecutive-prime gap of at least 22, with its left endpoint at most **1,350** above the final prime of the template. The gap can begin at that final prime. Nothing says that all depth-37 defects have one of the four template shapes.

In the seven-prime half-coordinate wheel, the right endpoints for A,B,C,D are 3,430,981, 3,430,981, 2,439,992, 2,439,994 mod 5,870,865. Starting from an endpoint, find the first neighboring pair of wheel units whose distance exceeds 10. The left endpoint is at relative offsets 361,361,675,673, respectively. The next ten positions are forbidden. Their factors in order are (3,7,5,3,23,17,3,5,7,3) for A/B and (3,7,5,3,13,17,3,5,7,3) for C/D. This is an absolute arithmetic barrier: the actual odd numbers represented by those positions are composite when the template starts above 23. Take the last prime before the forbidden block and the next prime. Its left endpoint lies between the template endpoint and the indicated left unit, and its physical gap is at least 22.

This also closes the [bounded-step component test](https://github.com/eliottcassidy2000/math/commit/141def889f9696286430b150edb0e92e27db577d) for these two-hot motifs: **a single wheel-compatible strip of half-gaps at most 10 cannot contain two**. A second template would have to start at least 990,987 half-units after the first, so the strip would cross the wheel barrier. No global hot quota is needed for this conclusion about the four specific templates. The unrestricted-spacer packing is not a model for the cap-nine strip.

Exact check of nearest barriers:
```js
const primes=[3,5,7,11,13,17,23];
const good=x=>primes.every(p=>x%p);
for(const [end,expected] of [[3430981,361],[2439992,675],[2439994,673]]) {
 let x=end; for(;;) {
  let y=x+1; while(!good(y)) y++;
  if(y-x>10) {
   if(x-end!==expected||y-x!==11)throw Error('distance');
   break;
  }
  x=y;
 }
}
```
