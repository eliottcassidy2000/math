# Rotation calibration in the one-cut Collatz population bound

Hardy's [primitive terminal count](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) refines [the one-cut itinerary theorem](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md) bounds the population of odd sites in the minimum band. The [marked rotation envelope](https://github.com/eliottcassidy2000/math/blob/d64032b89613fa645d98814d484b8bfe5f5cd5a9/research/collatz-gap-chain-phase-reciprocal-envelope.md) can calibrate the same population test without comparing any neighboring ranks. Together they give **122,250,256,182,004** odd sites at or above twice the minimum on every one of [Banthia's 447 listed rows](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), on the source's stated trajectory inputs. The worst relative bound is >2.6847%.

Decompose the actual time cycle into its consecutive visits to the minimum band [m,2m), with e such runs, plus the s outside sites. There are e runs because each ends in a distinct exit (and the one-cut theorem excludes an entirely contained cycle). Each run of L odd sites costs at most .727L+.575 in normalized reciprocal sum, by the phase argument on real heights and exact halvings in the linked envelope; it does not require the sites to be gap endpoints. The outside sites cost at most .5 each. Hence, with k odd sites and logarithmic return D=h log 2−k log 3,

    3mD < .727(k−s)+.575e+.500s ≤ .727k+.348s.

The one-cut theorem with e≤s also gives

    k−s < sr + 4(r+1)/3 + m/3^(r+1).

Eliminate m. If d/B is a rational lower bound on D, for every r≥0 the necessary condition reads

    s > [p(3k−4(r+1))−2181kB]/[3p(r+1)+1044B], where p=3000 d 3^(r+1).

This is separate from a prime-height or exact-period exclusion: one-cut controls how many sites can fit in any legal packet; rotation calibrates how much reciprocal weight each packet may spend. The construction works by keeping the time endpoints named, before folding into a residue phase. The 53-term block is needed only for the reusable reciprocal bound, not as a chosen orbit length.

## Replay using the source CSV as csv

```js
const B=10n**80n;
function logs(d) {
  let lo=0n;
  for(let j=0n;j<160n;j++) lo+=2n*B/((2n*j+1n)*d**(2n*j+1n));
  const den=321n*d**319n*(d*d-1n);
  return [lo,lo+160n+(2n*B+den-1n)/den];
}
const [l2]=logs(3n),[,u3]=logs(2n);

let min=null,rel=null,rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt), d=h*l2-k*u3;
  if(d<=0n) throw Error("log interval too wide");
  let best=0n,rr=0n;
  for(let r=1n;r<=90n;r++){
    const p=3000n*d*3n**(r+1n), num=p*(3n*k-4n*(r+1n))-2181n*k*B;
    const den=3n*p*(r+1n)+1044n*B;
    if(num>=0n&&num/den+1n>best){best=num/den+1n;rr=r;}
  }
  if(!min||best<min[1])min=[N,best,rr];
  if(!rel||best*rel[2]<rel[1]*k)rel=[N,best,k];
  rows++;
}
if(rows!==447||min[1]!==122250256182004n||min[2]!==33n||
   rel[1]*1000000n<=26847n*rel[2]) throw Error("unexpected");
```
