# A high-precision five-gram collision has sharp two-window hull 4M+1242

Let (M) be any positive multiple of (31\#=200560490130). Among the width-fifteen [full-modulus five-gram aliases](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md) whose two tapes lie on one line and whose translated union passes every prime wheel, the **exact minimum enclosing span is (4M+1242)**. Here overlapping windows may be considered, but their required sites must agree on any overlap. This is also an unconditional *lower bound* for actual consecutive-prime aliases at this reporting modulus. Attaining it with actual primes remains conditional.

The attaining parameters are (x=M+2), (z=3), shift (h=2M+1050), and either orientation. Each individual window has span (2M+192). The last 858 units of the shift are between the disjoint windows, not another change of gap inside them.

## Why the search is uniform in M

The complete mod-15 classification already applies since (15\mid M). In its only family let (x=2+kM), (k\ge1), and let (z\ge1) be the last half-gap. In the two tapes the physical gap (2x) follows offsets 62 and 122 respectively. The first tape's width is the same as the second's, (L=2x+182+2z).

Suppose the later start lies inside the earlier window before its (2x)-gap. Then it is a required site, at offset (h) at most 122. Both starts of the long gaps lie in the overlap. They must coincide: if they do not, the later of the two sites lies in the earlier long gap, a contradiction. When the earlier long gap begins at 62 and the later begins at (h+122), equality is impossible. In the opposite order equality asks for (h=60), which is not a required site of the earlier tape. Nor can the later start lie strictly in the interior of the earlier long gap. Therefore every feasible shift has (h=2x+b), with (b\ge62) in the first orientation and (b\ge122) in the other. This covers disjoint windows as well.

Now the enclosing span is (4x+D), with (D=182+2z+b). An explicit witness has (D=1234). It is enough to test (z\ge1), even (b), and the displayed lower bound on (b), up to (D=1234). This finite box is independent of (x). For all (x\ge2000), every overlap test in the box gives the same result: an offset or endpoint is affine with coefficient 0, 2, or 4 in (x), and its constant term is nonnegative and at most 1234. Equal-coefficient comparisons are constant, while unequal coefficients dominate these constants. The wheel tests through 31 depend only on (x\bmod31\#); a larger prime has more than the at most 32 required sites.

The replay reduces to the single representative (x=2+31\#), and finds exactly (D=1234,z=3,b=1046) in both orientations. Since all (k) have the same optimized constant, (k=1) wins. This makes precise how the [finite hull minimum for modulus 15](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) changes when the congruence read is strengthened.

For actual primes, any start above 31 must pass the wheel and overlap checks. No prime at most 31 begins with the requisite five half-gaps (1,2,4,8,16), checked directly below. For sharpness conditional on Dickson, place distinct CRT guards larger than the total hull at every unwanted interior site of the two attaining windows, following the [original two-window argument](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md).

## Exact replay

```js
const ps=[2,3,5,7,11,13,17,19,23,29,31],W=ps.reduce((a,b)=>a*b,1),x=W+2;
const off=w=>{let s=0;return [0,...w.map(v=>s+=2*v)]};
const t=z=>[[1,2,4,8,16,x,4,8,16,2,4,8,16,2,z],
           [1,2,4,8,16,2,4,8,16,x,4,8,16,2,z]].map(off);
const allow=(A,B)=>ps.every(p=>new Set([...A,...B].map(v=>v%p)).size<p);
const out=[];
for(let D=246;D<=1234;D+=2)for(let z=1;z<=(D-244)/2;z++){
 const b=D-182-2*z,L=2*x+182+2*z,h=2*x+b;
 for(let r=0;r<2;r++){
  if(b<(r?122:62))continue;let [A,B]=t(z);if(r)[A,B]=[B,A];B=B.map(v=>v+h);
  if(h<=L&&(A.some(v=>v>=h&&!B.includes(v))||B.some(v=>v<=L&&!A.includes(v))))continue;
  if(allow(A,B))out.push([D,z,b,r]);
 }
}
if(JSON.stringify(out)!=="[[1234,3,1046,0],[1234,3,1046,1]]")throw Error("minimum");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=Array.from({length:200},(_,i)=>i).filter(prime);
for(let i=0;P[i]<=31;i++)if([2,4,8,16,32].every((g,j)=>P[i+j+1]-P[i+j]===g))throw Error("small start");
```
