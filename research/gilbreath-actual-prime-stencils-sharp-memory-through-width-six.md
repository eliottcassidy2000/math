# Actual prime parity needs the full stencil buffer through width six

At exact lookahead, the [arbitrary-tape bound](https://github.com/eliottcassidy2000/math/blob/86b16ab2c7f28e55a999d8d1aebd86eb358a8658/research/gilbreath-prime-parity-sharp-finite-state-lookahead.md) is **also sharp on the actual prime tape** for every stencil of width w≤6, if the machine is stationary, has no external clock, and is required to be correct from the start over the tested prefix. In particular the row-3 stencil needs eight states. The proof uses explicit prime windows, not a prime-pattern conjecture.

For a stencil P with lowest and highest taps r and d, w=d−r. At lookahead d the machine sees one new input bit each step. Just after reading a w-bit buffer, continue for w inputs equal to zero. For each of the 2^w possible prior buffers, its next w outputs on that common continuation are distinct. To prove it take the last differing bit and the last step at which it contributes via the lowest tap; earlier differing bits have already exited the stencil. Thus states enumerated by distinct buffers cannot repeat. This is exactly the arbitrary-tape proof, but its bench of common continuations can be drawn from actual arithmetic.

Use the parity of the half-gaps of consecutive odd primes from 3. For each w≤6 all patterns b followed by 0^w occur, for all w-bit words b. The largest terminal prime among the *first* witnesses for each buffer is:

| w | Distinct states forced | Last required prime |
|--:|--:|--:|
| 1 | 2 | 101 |
| 2 | 4 | 677 |
| 3 | 8 | 6911 |
| 4 | 16 | 45007 |
| 5 | 32 | 241727 |
| 6 | 64 | 2273963 |

At width three the first witness endpoints in lexicographic buffer order are 503, 487, 491, 3359, 499, 227, 6911, 1217. Because this is a fixed set of finite witnesses, it does not by itself show the same sharp storage for a device allowed to turn on arbitrarily late. A periodic side clock likewise changes a lower bound on machine-only states into one on combined states. The result is parity, not a leading-wall height estimate.

```js
const N=2300000,P=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!P[p])for(let j=p*p;j<=N;j+=p)P[j]=1;
const primes=[];for(let p=3;p<=N;p+=2)if(!P[p])primes.push(p);
const want=[101,677,6911,45007,241727,2273963];
for(let w=1;w<=6;w++){
  const B=new Uint32Array(1<<w), mask=(1<<w)-1, ring=(1<<(2*w))-1;
  let v=0;
  for(let i=1;i<primes.length;i++){
    const b=((primes[i]-primes[i-1])/2)&1;
    v=(2*v+b)&ring;
    if(i>=2*w && (v&mask)===0 && !B[v>>w])B[v>>w]=primes[i];
  }
  if(B.some(x=>!x)||Math.max(...B)!==want[w-1])throw Error(w);
}
```

The [two independent tournament parity banks](https://github.com/eliottcassidy2000/math/blob/69a32f332c5fa79a474171037948cb05b1748899/research/gilbreath-pascal-two-color-cut-certificate.md) are the complementary question: a known cut can be read twice economically, but an arriving stencil must still distinguish all surviving past comparison words if they share a future continuation.
