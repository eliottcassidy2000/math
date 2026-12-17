# Three quartic offset tracks: exact cutoff 70 for the 3·5·7 wheel

The [two-offset quartic calculation](https://github.com/eliottcassidy2000/math/blob/133abadba59e1f3a6d04a90c662dad8c4177b772/research/gilbreath-quartic-checkpoint-two-offset-wheel-criterion.md) stops both tracks in each 21 indices using 3 and 7. For the same f(j)=j⁴+3j but offsets {0,2,4}, the corresponding exact cutoff for the 3·5·7 wheel is **70**: every intercept has a common composite checkpoint in any 70 consecutive indices, and the wheel lets at least one track survive throughout a 69-index interval.

Existence within a period has a direct matching proof. Each wheel prime can kill only one track at a time because the offsets are distinct modulo each prime. Prime 7 can hit every track. Prime 3 misses at most one track for every intercept because its image misses just one residue. Prime 5 also misses at most one because its image is {0,2,3,4}. Thus the allowed prime-to-track bipartite graph has a matching of all three tracks, and CRT makes the three chosen residues simultaneous. Neither two-prime subwheel of this bank can do so (indeed, none of its three two-prime subwheels can).

To make the cutoff sharp rather than just ≤105, compute the longest cyclic gap between common checkpoints. Exhaust all 105 intercept residues, and for each one compute its phase set H. The maximum size of an open arc between successive checkpoints is exactly 69. For intercept a=2 mod 105 the set H is {26,54,61}; the interval 62,...,130 inclusive contains no checkpoint. If desired use an odd representative a to ensure parity cannot rule out extra tracks. Testing the residues requires no assertion that any surviving value is prime: for the prime obstruction, the candidate values must exceed the sieve primes to exclude the usual equality exception.

```js
const P=[3,5,7],D=[0,2,4],N=105,f=j=>j**4+3*j;
const hist=new Map(); let cap=0;
for(let a=0;a<N;a++){
 const H=[];
 for(let j=0;j<N;j++)if(D.every(d=>P.some(p=>(f(j%p)+a+d)%p===0)))H.push(j);
 if(!H.length)throw Error("missing checkpoint");
 if(a===2&&H.join()!=="26,54,61")throw Error("sharp witness");
 const G=Math.max(...H.map((x,i)=>(H[(i+1)%H.length]+N-x-1)%N));
 hist.set(H.length,(hist.get(H.length)??0)+1);
 cap=Math.max(cap,G);
}
if(cap!==69||[3,4,5,7,8,9].map(h=>hist.get(h)).join()!=="14,14,28,14,21,14")
 throw Error("wheel replay");
```
This is a finite prescribed-rail model. The combinatorial change from two tracks to three is that the individual phase sets need an assignment of *different* primes; knowing only how many tracks each prime hits still leaves their overlap to be checked, as in the marked frieze gluing.
