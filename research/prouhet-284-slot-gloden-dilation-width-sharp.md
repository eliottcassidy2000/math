# The 284-slot Gloden dilation repair has a sharp width

The [156-mark universal repair](https://github.com/eliottcassidy2000/math/blob/f72db784f0ac9333d21fa7e843210c3f752f456e/research/prouhet-284-slot-sextic-library-minimal-bad-class-repair.md) fits 284 shared slots. This is **optimal** among libraries consisting of Gloden's ideal switch, any number of its exponent dilations and translations, and one 128-mark parity companion formed by a product of seven factors (1−z^s) with arbitrary positive integer steps. The length-284 companion step list is unique. This does not claim optimality with other small switches or parity stencils of another form.

## A radix-1 obstruction shared by all dilations

For the normalized Gloden polynomial Q(z)=P(z)/(z−1)^7, exact division gives Q(1)=−19,399,380. Every prime at most 19 divides this number. If a step s in the large companion is divisible by such a prime p, take any integer radix b≡1 mod p. Then its divided factor [s]_b vanishes mod p, as does Q(b). Every normalized dilation equals Q(b^m)[m]_b^7 up to sign; it vanishes too, because Q(b^m) reduces to Q(1). Translations cannot help. Hence all step prime factors are at least 23, regardless of which or how many Gloden dilations are used.

Below or at width 284 each step is at most 283, so there is no admissible composite step (23²=529). The steps are therefore 1 or primes ≥23. To produce 128 signed unit marks from seven factors all 128 subset sums must be distinct: each coincident exponent would reduce the available support below 128. In particular, no step repeats. The actual width of the companion is one plus the sum of steps.

## Exact packing check

Enumerating every choice of seven eligible steps with sum at most 283, including choices without the step 1, gives exactly one with distinct subset sums:

    1,23,29,31,43,47,109.

Its sum is 283. The existing Gloden-plus-doubling repair proves this companion can be used, so the combinatorial lower bound is achieved. It even generates the required ideal before choosing a radix, by the [obstruction-ring calculation for these same three switches](https://github.com/eliottcassidy2000/math/blob/6bc4619d4e58ca8f00c29b532aa27c8ee7d451c6/research/heraclitus-prouhet-284-slot-polynomial-repair-all-fields.md); that strengthening is not needed for the width lower bound.

```js
function Q(A,B){let p=Array(Math.max(...A,...B)+1).fill(0n);for(const a of A)p[a]=1n;for(const b of B)p[b]=-1n;for(let j=0;j<7;j++){let t=p.slice(1);for(let i=t.length-2;i>=0;i--)t[i]=p[i+1]+t[i+1];if(p[0]+t[0])throw Error("powers");p=t}return p}

const A=[0,18,27,58,64,89,101], B=[1,13,38,44,75,84,102];
const q=Q(A,B).reduce((s,x)=>s+x,0n);
if(q!==-19399380n||[2n,3n,5n,7n,11n,13n,17n,19n].some(p=>q%p))throw Error("radix-1 gates");
const isPrime=x=>{for(let d=2;d*d<=x;d++)if(!(x%d))return false;return x>1};
const opts=[1,...Array.from({length:261},(_,j)=>j+23).filter(isPrime)], ans=[];
function go(i,L,S,w){
 if(L.length===7){ans.push(L);return;}
 const left=7-L.length;
 for(let j=i;j+left<=opts.length;j++){
  if(w+opts.slice(j,j+left).reduce((s,x)=>s+x,0)>283)break;
  const t=opts[j];if(S.some(x=>S.includes(x+t)))continue;
  go(j+1,L.concat(t),S.concat(S.map(x=>x+t)),w+t);
 }
}
go(0,[],[0],0);
if(JSON.stringify(ans)!=="[[1,23,29,31,43,47,109]]")throw Error("missing compact step list");
```

Thus adding more Gloden dilations may repair more arithmetic exceptions, but cannot shorten the writable span of this parity companion. This is a finite-support result for integer switches, not a prime estimate.
