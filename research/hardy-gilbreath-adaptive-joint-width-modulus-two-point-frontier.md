# The 11-attempt prime-site frontier has exactly two corners

Use the 100-panel finite actual-transcript model: at most eleven attempted prime sites, at most one whole-site erasure, no rereads, and the charge of an attempted report is ceil(log₂ m) including if erased. All equal- or different-prime-power CRT constraints are allowed. The nondominated pairs (largest modulus, worst attempted bits) are exactly
    
    (527,37), (7871,36).

The former point is [Lagrange's sharp-cap bit optimum](https://github.com/eliottcassidy2000/math/blob/14c2f632f766a0cd3105661358e48075d6fa9f2e/research/lagrange-gilbreath-bit-cost-at-middle-modulus-frontiers.md) and 527 is the previously [proved global modulus floor at eleven attempts](https://github.com/eliottcassidy2000/math/blob/31964a87d518e3373c8f74d67f388753978b92df/research/erdos-gilbreath-adaptive-physical-site-modulus-frontier.md). The new assertion is that **7871 is forced to achieve Weil's full-CRT 36-bit optimum**, with only two optimal overlap first reports at that cap. It is not a bound for the hybrid or interior model.

## Exact scope of the search

On a loss in the overlap, the eight isolated components need one successful report each at at least two bits per report. This leaves at most three overlap attempts and at most 20 bits in the overlap. Every retained sole report that solves the overlap needs at least 15 bits by [Weil's single-site calculation and adaptive reduction](https://github.com/eliottcassidy2000/math/blob/a775b5ec4b3a9e8e6cb31aa1be71c0acff1905b1/research/weil-gilbreath-eleven-attempts-full-crt-36-bit-optimum.md), so all candidate strategies at cap 7871 must use pairs (a modulus at most 7871 costs at most 13 bits). Given first report r of width w, a clean pair avoiding r's site must cost ≤20−w, and there must be two distinct physical partners for r whose widths sum to at most 20−w. Conversely these choices give the requisite three-attempt overlap strategy. In both the retained and erased branches, every relevant pair considered here has summed width at most 18 (every useful other report costs at least two bits).

Scanning with cap 7871, both conditions hold only when the first report is 435679 mod 19 or 435679 mod 31. Both charge five bits. In either case the erased-root backup is forced, up to order:
    
    435763 mod 3 and 435733 mod 7871.

The retained-root partner choices can be 435733 mod 31 and 435763 mod 141 for the mod-19 root, or 435731 mod 47 and 435733 mod 221 for the mod-31 root. The first has clean overlap cost 10, the second at most 11 by using mod 47 before mod 221. In either case, if the erasure is in an isolated component, the other eight planned primary reports plus the spare and clean overlap cost at most 16+6+11=33 bits. An erasure in the overlap costs at most 16+20=36. Factors of two of valuation one may be removed without losing phase information. At the 36-bit optimum they cannot produce extra literal first reports, since they would increase the already tight erased-root branch by one bit.

## Replay extension

In [Weil's exact pair replay](https://github.com/eliottcassidy2000/math/blob/a775b5ec4b3a9e8e6cb31aa1be71c0acff1905b1/research/weil-gilbreath-eleven-attempts-full-crt-36-bit-optimum.md), set MAX=7871 and replace `max=2**(B-a)` by `max=Math.min(MAX,2**(B-a))`. Keep the same modulo-gcd phase conflict test. Drop the final call to solve and append:
```js
const Z=pairs(G,18), {X}=Z;
if(Z.inspected!==1765185||Z.pairs.length!==11510)throw Error("pair census");
const bw=m=>Math.ceil(Math.log2(m));
function roots(cap){
 const E=Z.pairs.filter(z=>z[1]<=cap&&z[3]<=cap).sort((a,b)=>a[4]-b[4]);
 const bank=new Map(),out=[];
 function add(i,m,j,n){
  const key=i+":"+m;if(!bank.has(key))bank.set(key,{i,m,p:new Map()});
  const M=bank.get(key).p;if(!M.has(j)||n<M.get(j))M.set(j,n);
 }
 for(const [i,m,j,n] of E){add(i,m,j,n);add(j,n,i,m);}
 for(const {i,m,p} of bank.values()){
  if(p.size<2)continue;
  const q=E.find(z=>z[0]!==i&&z[2]!==i);if(!q)continue;
  const v=[...p.values()].sort((a,b)=>a-b);
  if(bw(m)+Math.max(q[4],bw(v[0])+bw(v[1]))<=20)out.push([X[i],m]);
 }
 return out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
}
if(roots(7870).length||String(roots(7871))!=="435679,19,435679,31")throw Error("roots");
const j=X.indexOf(435679);
const spare=Z.pairs.filter(z=>z[0]!==j&&z[2]!==j&&z[4]<=15);
if(spare.length!==1||String([X[spare[0][0]],spare[0][1],X[spare[0][2]],spare[0][3]])!=="435763,3,435733,7871")throw Error("spare");
```

This is an exact width-versus-arithmetic-range tradeoff for the same finite transcript. No claim is made about finding these anchors before the actual data are known, or about an infinite leading wall.
