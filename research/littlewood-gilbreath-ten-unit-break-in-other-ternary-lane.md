# The other ternary lane first breaks at the ten-unit cap

For prime q≥23 with q≡2 mod 3, let H bound the half-gaps of consecutive odd primes supporting a positive run of q-multiples in the second normalized absolute-difference row. When H=q+t, the sharp uniform admissible lengths for t=6,7,8,9 are **4,8,8,10**. They are unconditional upper bounds for actual primes. At t=10 there is no uniform bound across q for admissible shapes, and none for actual primes conditional on Dickson. Together with the [first thresholds](https://github.com/eliottcassidy2000/math/blob/7b557b79bfe3dabe26bc810631676514ad098172/research/littlewood-gilbreath-odd-prime-four-unit-ceilings-five-unit-break.md), this is the first break in the q≡2 lane; the q≡1 lane already breaks at t=5.

## Exact finite ceiling

Inside the cone, all output values equal q because H−1<2q. The first differences alternate r and q+r for 0≤r<t. Since q>2t, every positive-output word has a long edge and all its raw labels lie in the two named shores [1,t] and [q+1,q+t]. A long edge joins a to q+r+a with 1≤a≤t−r; an adjacent short edge (even at a terminal end) cannot leave the corresponding shore. Search on the alternating labeled graph, rejecting a prefix when its sums cover a full wheel. Starting at offset zero is harmless, since coverage is translation invariant. A genuine start ≤13 is not exceptional: the initial second difference for those primes is less than 23, by the initial primes through 23. All wheel primes in this finite check are therefore smaller than the first prime of a qualifying run.

The exact admissible answers by q mod 5, listed in the order 1,2,3,4, are:
- t=6: 4,4,4,4.
- t=7: 5,8,6,8; columns 2 and 4 fall to 6 at q≡5 mod 7.
- t=8: 6,8,6,8; the same two corrections.
- t=9: 7,8,8,10; column 2 falls to 6 at q≡5 mod 7, and column 4 falls to 9 at q≡1 mod 7 or 8 at q≡5 mod 7.

The executable check tests every compatible class mod 3·5·7·11·13. In each class the full wheel leaves the same maximum as mod 3,5,7. The winners have at most thirteen marks, so any prime larger than 13 is inactive. In particular q=23 attains the shape ceiling at t=6, q=29 at t=7 and 8, and q=59 at t=9. Uniform maxima thus need no unproved claim about existence of primes in the parameter classes. Transferring actual marked positions and guarding every skipped position still uses the prime-tuples conjecture.

## Why seeing a cycle is not enough

At t=7 the mod-3 automaton already permits the four-gap word (3,q+5,q+7,5) and its reversal. Its advance is 2(q+10), which is never zero mod 5 for the primes in question. Repeating it forces a forbidden mark mod 5. The new loop at t=10 instead uses **(6,q+8,q+10,8)**, alternating q+2,2, with advance 2(q+16). For an N-gap prefix choose prime q≡−16 modulo every odd prime up to N+1. This is a reduced CRT class (16 has no odd prime divisors), and [Dirichlet's theorem](https://dms.umontreal.ca/~koukoulo/documents/publications/pnt.pdf) supplies arbitrarily large q. The interval's prefix offsets lie in {0,6,−2,−8} at each such prime. This set misses a class at 3 and has at most four sites at every other odd prime. The prime 2 sees only even full offsets, and larger primes cannot be covered by N+1 marks. The resulting N−2 positive outputs are therefore admissible for arbitrary N. This is the same four-mark mechanism as the [five-unit rotating cut](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md), but the fixed mod-5 barrier delays it in this lane.

```js
function longest(q,t,P=[3,5]){
 const A=[...Array.from({length:t},(_,k)=>k+1),...Array.from({length:t},(_,k)=>q+k+1)],F=P.map(p=>(1<<p)-1);let max=0,Ws=new Set();
 function d(r,l,w,a,m) {
  if(w.length>max){max=w.length;Ws=new Set();}
  if(w.length===max)Ws.add(w.map(x=>x>t?"q+"+(x-q):x).join(","));
  if(w.length>36)throw Error("cycle");
  for(const v of A) if(Math.abs(v-w.at(-1))===r+l*q){
    const b=a+v,j=m.map((x,i)=>x|(1<<(b%P[i])));
    if(j.some((x,i)=>x===F[i]))continue;
    d(r,1-l,[...w,v],b,j);
  }
 }
 for(let r=0;r<t;r++)for(let l=0;l<2;l++)for(const v of A)d(r,l,[v],v,P.map(p=>1|(1<<(v%p))));
 return [max-2,[...Ws]];
}

const maxes=[0,0,0,0],P=[3,5,7,11,13],M=15015;
let n=0;
for(let q=M;q<2*M;q++)if(q%3===2&&P.every(p=>q%p))
 for(let t=6;t<=9;t++){
  const a=longest(q,t,[3,5,7])[0],b=longest(q,t,P)[0];
  if(a!==b)throw Error([q,t,a,b]);
  const s=q%5,r=q%7;
  let want=t===6?4:t===7?[0,5,8,6,8][s]:t===8?[0,6,8,6,8][s]:[0,7,8,8,10][s];
  if((t===7||t===8)&&(s===2||s===4)&&r===5)want=6;
  if(t===9&&s===2&&r===5)want=6;
  if(t===9&&s===4&&(r===1||r===5))want=r===1?9:8;
  if(a!==want)throw Error([t,q,a,want]);
  maxes[t-6]=Math.max(maxes[t-6],a);n++;
 }
if(n!==11520||maxes.join()!=="4,8,8,10")throw Error("ceiling");
```
