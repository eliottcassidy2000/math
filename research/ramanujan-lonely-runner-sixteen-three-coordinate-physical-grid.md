# A three-coordinate physical grid lowers the sixteen-runner shape bound below 0.441

**Exact product-side bound, not a clearance of the sixteen-runner case.** In the [first-lap ellipsoid calculation](https://github.com/eliottcassidy2000/math/blob/b6a283de0051bb25dabb5071b15b439d476929ab/research/lonely-runner-sixteen-remove-ellipsoid-extremizers-first-lap.md), the normalized shape factor of any counterexample satisfies (R<441/1000). This sharpens the [one marked lap fence](https://github.com/eliottcassidy2000/math/blob/316eda150006b32481c8460f21c0e0fcb8c7aa1e/research/lonely-runner-sixteen-first-lap-integer-pocket-fence.md) without reducing the consecutive 92-prime target from the [Allikvere flag method](https://arxiv.org/html/2609.02604v2#S3). The fence below is unconditional as a restriction on normalized shapes; the product transfer has the same lower-case assumptions as the earlier flag calculation.

## Keep a third coordinate, and keep actual times

Normalize the largest speed to 1. Let (u,v,l) be the second largest, third largest and smallest speeds. In the zero-axis ellipsoid with (u\le3/5), the first-lap length argument gives (l<u/(15-2u)\le1/23<1/20), also if that interval is empty. With `phi(x)=x^(1/15)/(1+x)`, the objective satisfies
```
R <= 15 phi(1/14)^11 phi(u) phi(v) phi(l).
```
Use all 96 normalized times (d/16) with (d=16k+1,16k+8,16k+15) for (0\le k<32). The fastest runner is safe each time. Whenever (u) is safe (on **any** lap) and (1\le dl\le15), all runners other than the fastest and second fastest would be safe on their first lap if (dv\le15). Therefore a counterexample must satisfy (v>15/d) at every such time. Only the earliest such read is needed to obtain the strongest lower bound on (v).

Partition (u) at every in-range ((16j+1)/d,(16j+15)/d), and partition (l) at every in-range (1/d). In a closed cell the (u)-safe tests of its midpoint remain safe throughout (closed safety). For (l), test the lower requirement at the midpoint, where the cut guarantees it on the closure, and test the upper requirement at the upper endpoint. This gives only sufficient tests and is safe even at cut endpoints. Bound each of the three factors independently, after replacing (l)'s upper endpoint by its minimum with (u_{m hi}/(15-2u_{m hi})) and (v)'s possible range by ([15/d,u_{m hi}]) (use zero if no test). On every interval phi is maximized by clamping (1/14). The rational replay uses 1763 and 94 endpoints respectively. The largest relaxed box bound is about 0.440962, from (u\in[33/296,17/152]), (l\in[1/136,1/129]), and (v\ge15/159). It is not an attainable counterexample claim. The two non-zero-axis comparison regions of the earlier note already lie below 0.441, checked again using their rational denominators.

## Prime-local cross-check

In the [signed p=31 endpoint graph](https://github.com/eliottcassidy2000/math/blob/d9eee02799ec60c08b9f04cc7feada75dc22d3d0/research/lonely-runner-p31-signed-endpoint-cycle-gates.md), an all-unit counterexample needs another speed (>17M/47) to block the fastest runner's opposite endpoint (the +4 alternative is even more expensive). Hence the all-unit branch has (u>17/47). In the zero-axis (u\le3/5) region this alone improves the bound to (R<0.416): the earlier one-coordinate function (F(u)=\phi(u)\phi(u/(15-2u))) decreases beyond (17/47), by the earlier derivative polynomial, giving (15\phi(1/14)^{12}\phi(17/47)\phi(17/671)). This only cuts a shape region, not the full p=31 gate.

The [older runner atlas S379](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md) distinguishes actual endpoint protection from width observation. The [dyadic two-guard drop](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md) makes the same distinction in arithmetic phases. Here, keeping the physical time gives necessary intervals for the same named third speed; no residue-class assumption is needed for the grid itself. The next test is to register a fourth speed, letting the third speed take another lap rather than stopping at its first departure.

### Exact replay (JavaScript)

```js
const g=(a,b)=>b?g(b,a%b):a, q=(a,b)=>{let d=g(a,b);return[a/d,b/d]}, lt=([a,b],[c,d])=>a*d<c*b, min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a, mul=([a,b],[c,d])=>[a*c,b*d], pow=([a,b],k)=>[a**BigInt(k),b**BigInt(k)],mid=([a,b],[c,d])=>[a*d+b*c,2n*b*d],ph=([a,b])=>[a*b**14n,(a+b)**15n],opt=(a,b)=>ph(min(b,max(a,[1n,14n])));
function calc(N){let US=new Map(),LS=new Map();let ticks=[];const key=r=>r.join('/'), put=(m,a,b)=>{let r=q(a,b);m.set(key(r),r)};
put(US,0n,1n);put(US,3n,5n);put(LS,0n,1n);put(LS,1n,20n);
for(let k=0n;k<BigInt(N);k++)for(let t of [1n,8n,15n]) {let d=16n*k+t;ticks.push(d);if(20n<d)put(LS,1n,d);
for(let j=0n;;j++){let a=16n*j+1n;if(5n*a>=3n*d)break;put(US,a,d);a+=14n;if(5n*a<3n*d)put(US,a,d);}}
let sort=m=>[...m.values()].sort((a,b)=>lt(a,b)?-1:lt(b,a)?1:0);
let U=sort(US),L=sort(LS),pref=mul([15n**15n,1n],pow(ph([1n,14n]),11)), best=[0n,1n],at;
for(let i=1;i<U.length;i++){let [ua,ub]=[U[i-1],U[i]],um=mid(ua,ub),up=opt(ua,ub);
let good=ticks.filter(d=>{let r=d*um[0]%(16n*um[1]);return um[1]<=r&&r<=15n*um[1]});
for(let j=1;j<L.length;j++){let [la,lb]=[L[j-1],L[j]],lm=mid(la,lb);
// First-lap width: l<u/(15-2u); replace upper bound by substitution of ub.
let lhi=min(lb,[ub[0],15n*ub[1]-2n*ub[0]]);if(lt(lhi,la))continue;
let d=good.find(d=>lm[0]*d>=lm[1] && lb[0]*d<=15n*lb[1]);
let va=d?[15n,d]:[0n,1n];if(lt(ub,va))continue;
let val=mul(mul(up,opt(la,lhi)),opt(va,ub));
if(lt(best,val)){best=val;at=[ua,ub,la,lb,va].map(key);}
}}
return {best:mul(pref,best),at,U:U.length,L:L.length};}const {best,at,U,L}=calc(32);
if(!lt(best,pow([441n,1000n],15))||U!==1763||L!==94||at.join()!=="33/296,17/152,1/136,1/129,15/159")throw Error("grid");
const amin=[807n,500n], prod=a=>a.reduce(mul,[1n,1n]);
const H1=prod([[32n,23n],[49n,25n],pow(amin,13)]);
const H2=prod([[41n*23n+8n*23n+2n*41n,41n*23n],[43n,25n],[37n,20n],pow(amin,12)]);
for(const H of [H1,H2])if(!lt([225n,1n],mul(H,pow([441n,1000n],2)))) throw Error("non-skew");
const p31=prod([[15n**15n,1n],pow(ph([1n,14n]),12),ph([17n,47n]),ph([17n,671n])]);
if(!lt(p31,pow([52n,125n],15)))throw Error("p31 skew");
```
