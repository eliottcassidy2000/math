# One fractional guard recovers an entire Gilbreath boundary

This refines the [two adjacent guards](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md) and complements the [staggered quadratic certificate](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md). This is an exact read for a supplied tape, not an a priori estimate on the primes.

Let a be a finite nonnegative integer tape, let D be adjacent absolute difference, and let w_t=(D^t a)_0 be its left boundary. For an integer m≥2, multiply the whole tape by m and prepend a guard c>0. After t steps the guarded row is (g_t,m D^t a). Subtracting the mass of the unguarded scaled row from the mass of the guarded row yields exactly g_t. At the last step the unguarded row is empty and its mass is zero. Thus the complete difference-of-masses tape is a single state per step, with recurrence
```
g_0=c,     g_(t+1)=|g_t−m w_t|.
```

## A quarter-unit guard needs no parity data

If 2c is not 0 modulo m, the two residues c and −c are distinct, and all guard states have one of them. In every transition, the two putative scaled boundary values g_t−g_(t+1) and g_t+g_(t+1) are in different residue classes mod m: exactly one is divisible by m. That is the correct scaled boundary. Explicitly, use subtraction if the guard residues are the same, addition if they differ. Take m=4,c=1 to implement a quarter-unit guard without fractional arithmetic. In fact m=3,c=1 already works.

The residue condition is exact for a **uniform one-transition decoder**: if 2c=0 mod m, choose a positive guard state g≡c mod m large enough that there are distinct nonnegative lattice points mw and mw′ with midpoint g. They give identical g_(t+1). Such a large state can be reached in the first fold from c by taking w_0 large. For example, with m=1,c=1 the singleton tapes (0) and (2) both give (1,1). The uniform decoder fails for integral guards; it is not a claim that every fixed restricted input class has a collision.

## A half-unit guard gives a nonnegative anchored certificate

For m=2,c=1, g_t and g_(t+1) are both odd. The two possible unscaled boundary values (g_t±g_(t+1))/2 have opposite parity. The same single mass difference per row therefore recovers the wall whenever w_t parity is known. For the prime-gap tape starting at prime 2, the first gap is 1 and all other gaps are even, so each w_t is odd by induction.

In that anchored case a finite cone has all wall values equal to 1 if and only if
```
sum_{t=1}^{n}(g_t−1)=0,
```
where n is tape length and all terms are nonnegative. If all wall values are 1, the guard stays at 1. Conversely, if all g_t are 1, then |1−2w_t|=1 and the only odd possibility is w_t=1. This does not estimate that sum on an infinite prime input. It gives an exact one-guard alternative to the two-guard read, with a zero certificate in the anchored setting.

## Replay

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const sum=a=>a.reduce((s,x)=>s+x,0);
let decodes=0, anchored=0;
function check(a){
  for(const m of [2,3,4]){
    let s=a.map(x=>m*x), p=[1,...s], zero=true, safe=true;
    const isAnchor=a[0]===1&&a.slice(1).every(x=>x%2===0);
    while(s.length){
      const g=sum(p)-sum(s), w=s[0]/m;
      s=D(s); p=D(p);
      const h=sum(p)-sum(s);
      if(m!==2){
        const z=(g%m===h%m?g-h:g+h)/m;
        if(z!==w)throw Error("fractional guard");
        decodes++;
      }else if(isAnchor){
        const u=(g+h)/2,v=(g-h)/2;
        if((u%2===1?u:v)!==w)throw Error("anchored parity");
        zero&&=h===1; safe&&=w===1; anchored++;
      }
    }
    if(m===2&&isAnchor&&zero!==safe)throw Error("certificate");
  }
}
function gen(a){
  if(a.length)check(a);
  if(a.length<6)for(let x=0;x<5;x++)gen([...a,x]);
}
gen([]);
console.log({decodes,anchored});
```
