# Four-shore extremal wheel: the apex versus the number of ones

The [98-site four-prime bound](https://github.com/eliottcassidy2000/math/blob/012db17760b1dc8e4dd836d016982d09fa1b8c4c/research/euclid-gilbreath-four-shore-wheel-101-to-98.md) and [Hadamard's 84-site five-prime bound](https://github.com/eliottcassidy2000/math/blob/1bfdb5066ff0a7a8588482c7b29fd1214ab85f0b/research/hadamard-gilbreath-four-shore-five-active-prime-cutoff.md) classify the maximum literal-binary widths. Count all tapes using all four labels in the maximizing wheel slope/phase pairs. Compare the actual binary apex bit to the Hamming weight of the third row.

* Four primes, width 98: the index phases are exactly (s,j)=(34,478) and (1121,580), phase reported as a cyclic index shift. Each admits **53,231,616** tapes. The apex splits equally at *each* weight, not merely in total; the weights are every integer 36 through 58. Thus even the exact weight gives zero information about the apex under uniform choice.
* Five primes, width 84: the phases are (2047,8834), (12968,6098), (3412,6104), (11603,8828). The first reflected pair has 5,184 tapes at each phase; the second has 11,664. The apex still splits exactly in half, with identical conditional mean weight **104/3**, but the weight distribution differs. For the first pair weights 28 and 44 force apex zero. The conditional variances differ by 4 for the first pair and 4/9 for the second. With the first pair's phase known, optimal success from weight alone is 2972/5184 ≈57.33%, not 50%.

The exact counts for weights 28,30,…,44 are:
```
phase family     apex 0                         apex 1
2047            64 256 480 608 580 392 168 40 4    0 128 512 832 704 328 80  8 0
3412            80 448 1112 1592 1429 818 290 58 5  64 416 1120 1648 1460 802 268 50 4
```


## Replay and correctness

On an increasing affine tape, the integer third-row stencil is the one in the cited proofs. After that every later row is binary XOR. Its apex is also directly the XOR of the parities of a_i for i a binary submask of n−1, because taking differences mod 2 always gives adjacent XOR and the affine part cancels at these depths. Store this accumulating apex bit, the seen-color mask, the number of ones, and the last three labels. Each allowed transition adds its multiplicity to the state. The state contains every datum needed for the next transition and for the final report, which proves the count by induction. Reflection preserves the weight and apex, pairing the phases listed above.

A verifier for an individual phase follows. To recover the exact phase lists, loop through the slopes in the two earlier results and through 0≤st<M, keeping exactly the phases with nonempty output. Coordinates with no allowed label can be rejected before the transfer. This is a finite wheel count, not a distribution on primes.
```js
function tally(P,M,t,st,n){
 const A=Array.from({length:n},(_,i)=>[0,1,2,3].filter(a=>P.every(p=>(t*(st+i)+a)%p)));
 if(A.some(x=>!x.length))return null;
 let states=new Map([[0,{N:1n,min:0,max:0}]]);
 for(let i=0;i<n;i++){const E=new Map();
 for(const [state,r] of states)for(const d of A[i]){
  const v=state&63,ap=state>>6&1,used=state>>7;let z=0;
  if(i>=3){const a=v>>4,b=v>>2&3,c=v&3;z=Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));if(z>1)continue;}
  const key=((v&15)<<2)+d+64*(ap^((i&(n-1))===i?(d&1):0))+128*((used&15)|(1<<d)|(((used>>4)+z)<<4)), old=E.get(key);
  if(old){old.N+=r.N;old.min=Math.min(old.min,r.min+z);old.max=Math.max(old.max,r.max+z);}
  else E.set(key,{N:r.N,min:r.min+z,max:r.max+z});
 }
 states=E;if(!states.size)return null;
 }
 const out=[{},{}];for(const [state,r] of states)if(((state>>7)&15)===15){let A=out[state>>6&1],w=state>>11;A[w]=(A[w]??0n)+r.N;}
 return out.map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,String(v)])));
}
console.log(tally([3,5,7,11],1155,34,478,98));
console.log(tally([3,5,7,11,13],15015,2047,8834,84));
console.log(tally([3,5,7,11,13],15015,3412,6104,84));
```
