# The fifth A203069 double miss

**Exhaustive finite result.** The fifth consecutive prime pair whose primality A203069 never queries is **8,756,029,566,533 and 8,756,029,566,539**. Both integers occur in the permutation. The center is 8,756,029,566,527. This extends the [fourth-pair certificate](https://github.com/eliottcassidy2000/math/commit/543ab9c57ea63aa0c87669cf22af9dc825bf72e5) and the [no-fifth result through six trillion](https://github.com/eliottcassidy2000/math/commit/07f74005614d43550cf3d0978481743ff6265701).

The [exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) makes the scan exhaustive: beyond the prefix, the center p must be 47 modulo 210, the eleven sites of the fixed core must be prime, and p−36 and p−34 must both be composite. Between the fourth center and the fifth inclusive, just these two centers have the prime core:

| Center | p−36 | p−34 |
| ---: | --- | --- |
| 7,701,143,235,707 | composite | prime |
| 8,756,029,566,527 | composite | composite |

The first fails on the **opposite** collar from the core that lay between the third and fourth hits. At the fifth center, p−36=31·37·7,633,853,153 and p−34=11·29·1013·27,096,119. Its class mod 30,030 is 4247, giving only the −34 certificate on that wheel. Divisor 31 supplies the other certificate. No infinitude is asserted.

## Replay

Use the definitions from the [third-pair replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) up to but not including its line beginning `const hi=`. Then append the following. Each excluded residue through 997 certifies a divisor strictly smaller than the number tested. Strong probable-prime tests reject only certified composites. Ordinary trial division certifies every remaining full tuple and both collar classifications. All ordinary integer operations here stay below the exact integer limit of JavaScript numbers, and modular powers use BigInt.

```js
const lo=2722857425027, hi=8756029566527;
R.sort((a,b)=>a-b);
const points=[];
let visits=0, survive=0;
for(let base=Math.floor(lo/M)*M;base<=hi;base+=M)for(const r of R){
  const p=base+r;
  if(p<=lo||p>hi)continue;
  visits++;
  let ok=true;
  for(const [q,t] of T)if(!t[p%q]){ok=false;break;}
  if(!ok)continue;
  survive++;
  if(A.every(b=>prime(p+b))&&A.every(b=>trial(p+b)))
    points.push([p,trial(p-36),trial(p-34)]);
}
if(visits!==101518768||survive!==41103||
   JSON.stringify(points)!=="[[7701143235707,false,true],[8756029566527,false,false]]")
  throw Error("unexpected fifth-pair census");
if(hi-36!==31*37*7633853153||hi-34!==11*29*1013*27096119||hi%30030!==4247)
  throw Error("fifth-center collar check");
console.log({visits,survive,points,fifthPair:[hi+6,hi+12]});
```
