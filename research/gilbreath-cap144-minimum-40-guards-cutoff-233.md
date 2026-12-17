# A minimum-cardinality cap-144 guard bank with no prime above 233

[Hadamard's exact guard minimum](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md) is 40 after the forced guards 3, 5 and 7. Its witness reached prime 313. [Hardy's fixed-promotion analysis](https://github.com/eliottcassidy2000/math/blob/a9d3265536faf022e187c58bce7e9175977f0059/research/hardy-gilbreath-cap144-fixed-stage-no-hyperedge-completion.md) shows that cutoff cannot be improved in the original 17-choice branch, even by allowing triples. A different branch gives **40 guards with largest prime 233**: promote 18 choices covering 101 of the 145 required sites, then match the remaining 44 sites with 22 different unused primes. There are no singleton guards.

The two competing objectives can be optimized together much farther than the old branch indicated. This establishes a cutoff upper bound, not a sharp lower bound on the cutoff, and it does not establish a consecutive-prime occurrence. The witness was found by limiting the promotion and rainbow matching search to primes ≤251, including the singleton choices. The witness actually uses no prime above 233.

```js
const V=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,6],[37,4],[41,19],[43,38],[47,16],[53,47],[59,23],[61,3],[67,21],[71,42],[79,53],[89,35]];
const Q=[[127,4],[149,96],[137,123],[73,27],[83,37],[113,108],[101,5],[97,48],[109,71],[157,95],[139,19],[223,8],[181,146],[103,85],[199,77],[163,62],[151,92],[193,122],[107,58],[191,75],[233,87],[131,16]];
const W=[0,12,18,36,90,162,227,257,305,323,335,341];
const P=[[3,1],[5,4],[7,2],...V,...Q];
const U=Array.from({length:342},(_,i)=>i).filter(i=>!W.includes(i)&&P.slice(0,3).every(([p,r])=>i%p!==r));
const C=U.filter(i=>V.every(([p,r])=>i%p!==r));
const isPrime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const pairs=Q.map(([p,r])=>C.filter(i=>i%p===r));
const ok=P.length===43&&new Set(P.map(z=>z[0])).size===43&&
  Math.max(...P.map(z=>z[0]))===233&&P.every(([p,r])=>isPrime(p)&&W.every(i=>i%p!==r))&&
  U.length===145&&C.length===44&&pairs.every(a=>a.length===2)&&new Set(pairs.flat()).size===44;
if(!ok)throw Error("certificate");
```

Assign residue r at p by start ≡−2r mod p. These guards all coexist by CRT; for large starts, divisible sites are composite. The chosen prime sites still require a separate prime realization.

**Concurrent improvement:** [Kaczynski's certificate](https://github.com/eliottcassidy2000/math/blob/2a70d67f99ad04f77cd3d9b64c03e3ef95a3c444/research/gilbreath-cap144-optimal-40-guard-cutoff-223-and-rigidity.md) reduces the largest prime to 223 at the same guard count. The 233 witness remains an independent certificate, not the frontier.
