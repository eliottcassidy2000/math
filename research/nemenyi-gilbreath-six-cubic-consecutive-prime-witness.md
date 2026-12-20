# Six consecutive primes pass every five-site board on a cubic bend

The [seven-site forcing lemma](https://github.com/eliottcassidy2000/math/blob/557a8e98f0fe2399c628ad7e8741cf4c415a544c/research/nemenyi-gilbreath-polynomial-digit-host-density-barrier.md) is sharp even on actual consecutive primes. The six consecutive primes
```
49125619 49125683 49125709 49125721 49125743 49125799
```
have span 180, and both signed fourth differences vanish. Every five-point selection has ten distinct positive half-gap board entries. The [prime-wheel floor](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc988185f1ed35037520b6f58bfe401706327c0/abstract-concepts/polynomial-digit-carry-color-sign-safe-block.md) is 170, so the observed minimum lies just one span rung above it (the span must be a multiple of ten once all primes are odd). A complete scan below 100,000,000 finds exactly 3,813 odd-prime consecutive six-windows with vanishing fourth differences, and only the displayed window passes every deletion test. The starting-at-2 window fails the moment test. This gives an unconditional earliest-start witness, but does not rule out a span-170 witness beyond the scan.

## Local sign geometry

Write the five half-gaps of the witness as (32,13,6,11,28). Their first differences are (−19,−7,5,17), an arithmetic progression of step 12. For any cubic six-site sequence passing every five-point board, the four gap differences must have exactly two of each sign in order: a zero is itself forbidden, and three same-sign consecutive differences force a repeat in one consecutive five-site board. In the convex case parameterize the middle gap by c and the change in slope by q>0. The only possibility is
```
(c+q+2r, c+r, c, c+q−r, c+3q−2r),  with  0<r<q.
```
Here c=6, q=12, r=7. Hence the physical span is 10(c+q), and reflection just interchanges r and q−r. The concave case reverses the offsets from the middle gap c; the span is 10(c−q). The collision at seven sites and its six-site escape use the location of the slope sign switch, not the parity carrier alone.

## Exact certificate

The six boards, in order of omitted point, are:
```
13 6 11 28 7 5 17 2 12 10
45 6 11 28 39 5 17 34 12 22
32 19 11 28 13 8 17 5 9 4
32 13 17 28 19 4 11 15 7 8
32 13 6 39 19 7 33 12 26 14
32 13 6 11 19 7 5 12 2 10
```
Trial-divide each odd integer from the first to the last prime. The six given primes have no trial divisor through their square roots; every other odd integer has a divisor. These are the first odd divisors, in order, with the input itself printed at each prime:
```
49125619 3 29 5 3 7 17 3 5 11 3 193 7 3 53 1559 3 211 5 3 11 13 3 5 41 3 7 67 3 23 61 3 49125683 5 3 463 563 3 5 19 3 59 11 3 3931 49125709 3 7 5 3 1049 49125721 3 5 7 3 31 17 3 43 13 3 49125743 5 3 41 37 3 5 6991 3 479 47 3 17 7 3 19 5 3 5659 1693 3 5 599 3 11 31 3 7 49125799
```

Reproduction of the full scan (the sieve omits 2, tested separately):
```js
const N=100_000_000,C=new Uint8Array((N+1)>>1);
for(let i=3;i*i<N;i+=2)if(!C[i>>1])
  for(let j=i*i;j<N;j+=2*i)C[j>>1]=1;
const ok=x=>x.every((_,i)=>{
  const y=x.filter((_,j)=>i!==j);
  let q=y.slice(1).map((v,j)=>v-y[j]), all=[...q];
  while(q.length>1){
    q=q.slice(1).map((v,j)=>Math.abs(v-q[j]));all.push(...q);
  }
  return all.every(Boolean)&&new Set(all).size===10;
});
let a=0,b=0,c=0,d=0,e=0,patterns=0;
const survivors=[];
for(let f=3;f<N;f+=2)if(!C[f>>1]){
  if(a&&a-4*b+6*c-4*d+e===0&&b-4*c+6*d-4*e+f===0){
    patterns++;
    if(ok([a,b,c,d,e,f]))survivors.push([a,b,c,d,e,f]);
  }
  a=b;b=c;c=d;d=e;e=f;
}
console.log(patterns,survivors);
```

This is a consecutive-prime result about interior boards, not a counterexample to the leading ones of Gilbreath's conjecture.
