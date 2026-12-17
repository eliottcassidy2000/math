# The reporting modulus gives six possible slopes for the five-gram prime hull

Let (M\ge2000) be any positive multiple of 15. In the [sharp width-fifteen full-modulus family](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md), write (H(M)) for the shortest enclosing span of two jointly wheel-admissible windows on one line, with exact agreement of required sites on any overlap. Define (k(M)) as the least positive integer (k) with
$
 2+kM \bmod 7\in\{0,2,3,5\},\qquad
 2+kM \bmod 11\notin\{4,7\}.
$
Then
$
  H(M)=4k(M)M+O(1),
$
with a uniform absolute error. The leading coefficients are **4, 8, 12, 16, 20, 24**, on **36, 22, 3, 13, 2, 1** of the 77 residue classes of (M) modulo 77 respectively (restricted to multiples of 15). The 24-slope is exactly the class (M\equiv74\pmod{77}), for example (690\pmod{1155}). The bounded intercept is eventually periodic, with period dividing (31\#). On multiples of (31\#) the earlier [explicit intercept 1242](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md) remains exact.

## The local obstruction that changes the slope

In the classified family the swapped letters are (x=2+kM) and 2, and there is one common positive final half-gap (z). For each odd prime up to 13, enumerate (x,z\bmod p), requiring each window individually to miss a residue for the prime offsets. The projection onto (x) is

```
prime    allowed x classes (some common tail z, separate starts)
3        2
5        2
7        0,2,3,5
11       0,1,2,3,5,6,8,9,10
13       all
```

Each window has 16 sites, so every prime from 17 on automatically leaves a class. Each choice of (x) passing these tests has a single common (z\le15015=3\cdot5\cdot7\cdot11\cdot13) by CRT on the allowed tails. Given such (x,z), at each prime through 31 choose any allowed start for each window; their difference fixes an allowable shift residue. CRT makes these into one even shift residue modulo (W=31\#), and we may choose (L<h\le L+W), where (L=2x+182+2z). The resulting disjoint placement passes all prime wheels (larger primes have more than 32 required sites). For (M\ge2000) the depths always differ, 5 and 6. This proves (k(M)) is precisely the smallest admissible gap multiplier even for the joint model, not just necessary at the separate wheel.

## Matching bounds and periodic constant

The geometric overlap argument of the [high-modulus calculation](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md) gives (h=2x+b\ge2x+62), even if overlap is permitted. Consequently for any viable (k),
$
  4x+246\le h+L\le 4x+W+60424
$
where the upper bound asserts existence, by using the preceding CRT choices. Replace (x) by (2+kM). For sufficiently large (M), the least viable (k(M)) dominates every larger one because consecutive slope terms differ by (4M), while the intercept budget is absolute. For that fixed (k), search the finite box (182+2z+b\le W+60424) and (b\ge62). Relative order and overlap stabilize uniformly once (x) exceeds the box constants, because each translated site has coefficient 0, 2, or 4 in (x). The prime checks depend only on (x\bmod W), and (k(M)) depends only on (M\bmod77) with (77\mid W). Thus (H(M)-4k(M)M) is eventually periodic modulo (W). The order-cost upper bound does not imply the required sites are prime. As usual, exact consecutive realizations would follow from Dickson plus CRT guards for the unwanted sites, not from the wheel by itself. The geometric and residue lower bounds apply to actual starts above 31, and the fixed leading five gaps exclude the finitely many smaller starts as in the linked proof.

## Exact replay for the six slopes

```js
function off(w){let s=0;return [0,...w.map(x=>s+=2*x)];}
function words(x,z){return [
 [1,2,4,8,16,x,4,8,16,2,4,8,16,2,z],
 [1,2,4,8,16,2,4,8,16,x,4,8,16,2,z]
].map(off);}
const ps=[3,5,7,11,13],T=new Map;
for(const p of ps){
 const x=[];
 for(let a=0;a<p;a++)for(let z=0;z<p;z++)
  if(words(a,z).every(w=>new Set(w.map(v=>v%p)).size<p)){x.push(a);break;}
 T.set(p,x);
}
if(JSON.stringify([...T.values()])!=="[[2],[2],[0,2,3,5],[0,1,2,3,5,6,8,9,10],[0,1,2,3,4,5,6,7,8,9,10,11,12]]")
 throw Error("local projection");
const cnt=Array(6).fill(0),top=[];
for(let m=0;m<77;m++){
 let k=1;while(![7,11].every(p=>T.get(p).includes((2+k*m)%p)))k++;
 if(k>6)throw Error("clock");
 cnt[k-1]++;if(k===6)top.push(m);
}
if(String(cnt)!=="36,22,3,13,2,1"||String(top)!=="74")throw Error("census");
```
