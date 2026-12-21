# Two active primes force a cross-wheel cutoff for a binary shore

This extends [Erdős's forced-bond defect polynomial](https://github.com/eliottcassidy2000/math/blob/d4e46b179e202a8cc082fad76fc8d28fed1a8b72/research/erdos-gilbreath-wheel-forced-bonds-defect-polynomial.md) and [Cauchy's marked seam wheel](https://github.com/eliottcassidy2000/math/blob/b21f6943239d587aee2c7881b1183d452b6dbe8a/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md). The new obstruction acts before counting bits: opposite single-prime forced colors can occupy the same site. In the arithmetic tensor this is an unavailable diagonal address, not merely an extra charge on the defect budget.

Take marked values P+2(t i+c b_i), i=0,…,n−1, b_i binary; t and c are integers. An odd prime p is active if p divides neither t nor c. Assume all marked values exceed the primes being tested (or work purely in the wheel). At p, the residues u_p=−P/(2t) and u_p−c/t force opposite bits. For two distinct active primes p,q there are precisely two contradictory index classes modulo pq. By CRT their difference D satisfies
```
D = c/t (mod p),    D = −c/t (mod q).
```
Here D is represented in [1,pq−1]; swapping the contradictory classes replaces D by pq−D. For fixed t,c but free P the exact longest segment surviving these two primes is max(D,pq−D)−1. The upper bound is the gap between adjacent contradictory classes; it is attained because changing P translates both classes by an arbitrary residue mod pq. All noncontradictory positions have at least one available bit. In particular n≤pq−2 universally. Equality is possible at this two-prime level when D=±1.

For unit scale, every distinct pair of odd primes not dividing t must consequently have product ≥n+2. Equivalently the prime support of t must cover every pair with product ≤n+1. In particular at most one prime p≤sqrt(n+1) can be absent from t. This does not assume a small defect or alternating tape. It is a necessary condition, not an assertion that all prime pairs can be made simultaneously sharp.

## Exact 13-site boundary for p=3, q=5, c=1

If neither 3 nor 5 divides t, 14 sites are impossible. At 13 the two conflicts must be adjacent. Solving D=±1 forces t≡4 or 11 mod 15. The permissible odd base classes and choices are exactly
```
t mod 15   P mod 30    tape mask
4         11          ?01101?01001?
11        17          ?10010?10110?
```
Each question mark is an independent bit. For k distinct values of i−b_i the defect h=2k−13 equals 13 minus twice the number of 01 rises. Among the 16 charts the counts are h=3: 2, h=5: 12, h=7: 2. Thus at the sharp cross-wheel width the minimum defect is 3. This two-prime saturation places a stronger arithmetic condition than the bare width cutoff.

Imposing *all* primes gives the following exact minimum positive slopes t≥2 on this boundary. The table gives an admissible tape, not an observed consecutive-prime block.
```
h   minimum t   witness tape
3   56          0100100101101
5   34          0011011010010
7   11          1100100101100
```
For each smaller t one only tests t≡4,11 mod15 and 8 tapes. A prime >13 cannot obstruct 13 offsets. At p=3,5,7,11,13 compute the set of P for which no marked offset is zero after translation; each set must be nonempty, and CRT aligns them. All the bounds above can be reproduced with:
```js
const ps=[3,5,7,11,13], mins={};
for(let t=2;t<=56;t++){
  const s=t%15===4?"?01101?01001?":t%15===11?"?10010?10110?":null;
  if(!s) continue;
  for(let mask=0;mask<8;mask++){
    let j=0;
    const b=Array.from(s,c=>c==="?"?(mask>>j++)&1:+c);
    const h=13-2*b.slice(1).filter((v,i)=>v&&!b[i]).length;
    if(ps.every(p=>Array.from({length:p},(_,P)=>P)
      .some(P=>b.every((v,i)=>(P+2*(t*i+v))%p!==0))))
      mins[h]??=[t,b.join("")];
  }
}
console.log(mins);
```
The boundary and each minimum have conditional actual-prime realizations under Dickson: assign separate guard primes larger than the span to all skipped odd offsets, use the unique guard residue that makes its skipped offset composite, and observe that none of the retained forms is zero at its guard. This yields one CRT progression on which the retained forms remain admissible. It says nothing about the prime-2 wall. By contrast an actual shorter example is the consecutive block from 13 to 53, eleven primes, with P=11 and t=2; both wheel primes are active there.
