# Two full consecutive-prime cubes with starting wheel phase fixed modulo 30030

The [previous mod-30030 scan](https://github.com/eliottcassidy2000/math/blob/f3e47ad536d27e457473f545139ced7663b0f8a0/research/euclid-gilbreath-actual-prime-collisions-mod30030.md) found four masks each at phases 11309 and 14389 below 100 billion. A progression-only sieve beyond that cutoff supplies the missing four masks **at both phases**. Each entry is the start of an actual block of eight consecutive primes, ending 102 later.

|Mask|Start mod 30030 = 11309|Start mod 30030 = 14389|
|---:|---:|---:|
|0|384948455189|192201503869|
|1|64339406429|112292574769|
|2|55618694429|22644496249|
|3|264471398489|642547329799|
|4|6876370799|97648415239|
|5|103058106449|415764553579|
|6|1421961839|34474094029|
|7|189607389269|70160725009|

For bit j=0,1,2, the corresponding adjacent gap pair is (12,18) if bit j is 0 and (18,12) otherwise. The final gap is 12. The depth-six apices equal six times the parity of the mask. In each phase, the four even and four odd windows have identical **joint histograms on every pair of named gaps**, since those gaps depend on at most two switch bits and either parity bank projects uniformly on any two bits. Thus the fixed starting wheel phase modulo all primes through 13, plus those low-order marginals, still cannot distinguish a zero-apex bank from a six-apex bank. This is a bulk result, not a counterexample at the prime-2 wall.

The search sieved the eleven possible endpoints on each of the two progressions in blocks, then rejected any undesignated prime. The following independent replay uses only direct trial division, certifying every one of the 103 integers in each block. It does not assert minimality of the displayed starts.

```js
const banks={"11309":[384948455189,64339406429,55618694429,264471398489,6876370799,103058106449,1421961839,189607389269],"14389":[192201503869,112292574769,22644496249,642547329799,97648415239,415764553579,34474094029,70160725009]};
function prime(n) {
  if(n<2)return false;
  if(n%2===0)return n===2;
  for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
  return true;
}
for(const [phase,starts] of Object.entries(banks)) {
  for(const [w,n] of starts.entries()) {
    const exp=[0,...[0,1,2].flatMap(j=>[30*j+((w>>j&1)?18:12),30*(j+1)]),102];
    const got=Array.from({length:103},(_,i)=>i).filter(i=>prime(n+i));
    if(n%30030!==+phase||String(exp)!==String(got))throw Error([w,n,exp,got]);
    let a=got.slice(1).map((x,i)=>x-got[i]);
    while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
    if(a[0]!==6*(w.toString(2).replaceAll("0","").length%2))throw Error([w,a]);
  }
}
```