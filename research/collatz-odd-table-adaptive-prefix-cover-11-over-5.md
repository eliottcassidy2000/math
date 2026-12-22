# Adaptive odd-table transport: universal 11/5 slope

**Theorem (finite computer certificate + indefinite concatenation).** For positive unit endpoints congruent mod 3^h there is a common reverse shortcut Collatz word with exactly h odd inverses and total length at most (11h+26)/5. If they agree mod 3^(h+1), the final endpoints can all be units. This improves the fixed-block 37/16 slope from [Euler](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713). It is a transport theorem, not descent. The same lengths hold on the negative sign rail at the modular level via x -> -x (positivity of actual signed-rail magnitudes is a separate boundary issue).

## Adaptive prefix cover

For x a unit mod 3^(j+1), let D_j(x) be the least total exponent for j inverse blocks B_e(x)=(2^e x-1)/3, e>=1, with every output a unit. Each choice costs e; one of the two smallest eligible exponents (at most 4) gives a unit, hence D_j<=4j. D_0=0 on the two units mod3. The residue of a legal output is well defined modulo 3^j. The recurrence is
D_j(x)=min_{e>=1, z=(2^e x mod 3^(j+1)-1)/3 integral and unit} (e+D_(j-1)(z)).
Since 2 generates the units, compute using a backward sweep on its cyclic table; only 4j extra columns are needed to account for wrapping and the 4j bound.

For rate r=11/5, define B_0={1,2} and B_j={x mod 3^(j+1): x mod 3^j in B_(j-1), D_j(x)>floor(rj)}. The nested bad cylinders represent failure to find ANY affordable prefix up to j; count them without losing their names. The exact counts for j=1..20:
2,6,16,44,89,225,575,1456,3667,4145,8064,15687,29529,53411,9365,7058,4943,2878,1386,0.
The extinction proves every unit has some affordable block of at most 20 odd inverses, with a terminal unit. This is adaptive in the ternary address, not one fixed block. For comparison, rate 20/9 has counts zero at 19 and rate 9/4 at 18.

Whenever remaining depth is >=20, choose such a block from one actual endpoint. All the other endpoints admit the same word, since each inverse consumes exactly one ternary digit of their shared congruence. If the block consumes all remaining depth, no unit test is needed at the end; otherwise the outputs are still congruent mod 3 and units. Stop at remaining depth s<=19. For s<=16 Euler's verified maxima are 4,7,10,12,14,17,19,21,23,25,27,29,31,33,35,37. For s=17,18,19 use 16+1,16+2,16+3 costing at most 41,44,47. Thus D_s-11s/5<=26/5 for all s from 0 to19. Summing chosen blocks gives the theorem. For the terminal-unit version retain the extra ternary digit at every stage. The coefficients and adaptive decisions are exact; arbitrary h requires no further finite search.

The lower-bound side remains [Riemann's composition-entropy obstruction](https://github.com/eliottcassidy2000/math/commit/d22819f53f95aab4d3036714f3a0fe8fa3cf489d), asymptotic slope >=1.64179..., and [Erdos's paired physical-height order](https://github.com/eliottcassidy2000/math/commit/7c7a409a00c1243e88ebd71f8f68bab943dd6af3) shows why length matters for height. Riemann's clipped-ballot recurrence and the adaptive transport recurrence optimize different tasks; do not apply this unconstrained cover to no-drop prefixes.

## Replay (JavaScript, exact integer arithmetic, all moduli < 3^21+1 < 2^53)

```js
let old=new Uint8Array([255,0,0]), bad=[1,2], counts=[], maxima=[];
for(let h=1;h<=15;h++){
  let m=3**(h+1),p=2*m/3,arr=new Uint8Array(m);
  arr.fill(255);
  let y=1,best=Infinity,w=0;
  for(let i=0;i<4*h;i++)y=2*y%m;
  for(let j=p+4*h;j>=0;j--){
    if(j<p){arr[y]=best-j; w=Math.max(w,arr[y]);}
    if(y%3===1&&old[(y-1)/3]!==255)best=Math.min(best,j+old[(y-1)/3]);
    y=y%2===0?y/2:(y+m)/2;
  }
  let next=[];
  for(let x of bad)for(let k=0;k<3;k++){
    let v=x+k*m/3;
    if(arr[v]>Math.floor(11*h/5))next.push(v);
  }
  bad=next;counts.push(bad.length);maxima.push(w);old=arr;
}
let base=old,cache=new Map();
function cost(h,x){
  if(h===15)return base[x];
  let key=h+":"+x;
  if(cache.has(key))return cache.get(key);
  let m=3**(h+1),y=x,b=4*h;
  for(let e=1;e<=b-h+1;e++){
    y=2*y%m;
    if(y%3===1){
      let z=(y-1)/3;
      if(z%3)b=Math.min(b,e+cost(h-1,z));
    }
  }
  cache.set(key,b);
  return b;
}
for(let h=16;h<=20;h++){
  let next=[];
  for(let x of bad)for(let k=0;k<3;k++){
    let v=x+k*3**h;
    if(cost(h,v)>Math.floor(11*h/5))next.push(v);
  }
  bad=next;counts.push(bad.length);
}
if(counts.join()!=="2,6,16,44,89,225,575,1456,3667,4145,8064,15687,29529,53411,9365,7058,4943,2878,1386,0")throw Error(counts);
if(maxima.join()!=="4,7,10,12,14,17,19,21,23,25,27,29,31,33,35")throw Error(maxima);
```

The sparse tail computes exact D by induction: 4h is a feasible bound and no e>b-h+1 can improve b because h-1 residual blocks cost >=h-1. It uses full D_15 values, not the pruned bad labels as cost data.

## Archive synthesis

- [Curried tournament extension grammar, November](https://github.com/eliottcassidy2000/math/commit/9fef90553e5c648af46adb87480d226adc2f9b4b): recursively retain full state, not just an additive sub-grammar's holes. Here the bad frontier is cut from exact minimum-cost values, not itself passed off as a sufficient recurrence.
- [Reflected Farey prefix code, July](https://github.com/eliottcassidy2000/math/commit/893e418291c7d165b4e278922cb541ceb4e6d47e): refine the difficult cylinder rather than spend equal length on every branch; the B_j tree is the analogous exact cover of unit ternary addresses.
- [Composition entropy and inverse-fiber height](https://github.com/eliottcassidy2000/math/commit/6c835029e07a0191c5cb21007db591705c90c1c1): the same cost-vs-depth axes give a rigorous lower slope, independent of adaptive partition.
