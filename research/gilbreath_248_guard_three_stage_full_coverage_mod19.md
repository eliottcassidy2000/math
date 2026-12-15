# Three modular reads recover every safe projected guard tuple

In the [248-gap envelope](https://github.com/eliottcassidy2000/math/blob/f4d0fb0b03da82519e5c47a203fba4c73a6bed6b/research/gilbreath_248_guard_mod6_fixed_bank_exact_coverage_frontier.md), read a+b+3f mod 6, d mod 6, and c+2e mod 19. Reject when the first read is outside {0,1}, otherwise reject precisely when the second is 5 and the third is 17 or 18. Since 0≤c+2e≤18, 17 and 18 are precisely the cases e=6 and c≥5. This fixed bank classifies all 2352 projected tuples and accepts exactly 876. Adaptively, skip any unread probes once the answer is determined.

For this three-stage organization (external test, d, final linear probe on c,e), 19 is the smallest possible modulus for the last probe. This is not a lower bound for arbitrary redesigned three-read banks. Exhaustive replay over all 2108 possibilities for modulus 2 through 18 (there are 2108 pairs of coefficients):
```js
let tested=0;
for(let m=2;m<=19;m++){
  const winners=[];
  for(let u=0;u<m;u++)for(let v=0;v<m;v++){
    if(m<19)tested++;
    const forbidden=new Set([(5*u+6*v)%m,(6*u+6*v)%m]);
    let ok=true;
    for(let c=0;c<7;c++)for(let e=0;e<7;e++)
      if(!(c>=5&&e===6)&&forbidden.has((u*c+v*e)%m))ok=false;
    if(ok)winners.push([u,v]);
  }
  if((m===19)!==(winners.length>0)) throw Error("frontier");
}
if(tested!==2108)throw Error("count");
```
