# A consecutive-prime corner of the cap-six arithmetic torsion hexagon

The [two-gap mod-three hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/55917a194321cb08abb9e8fc24709657fdcfa769/abstract-concepts/gilbreath-crown-two-gap-mod-three-hexagon.md) has an unconditional actual-prime corner. Its full [admissible simultaneous CRT lift](https://github.com/eliottcassidy2000/math/blob/f93766a878982b3de7ef72c0b3a600a8571c3e87/research/littlewood-gilbreath-crown-admissible-99-tuple-shore-guards.md) is still conditional.

At root **2,420,506,051** the consecutive prime offsets in [0,78] are

    0, 6, 18, 22, 28, 40, 46, 52, 60, 66, 78.

The half-gap tape is `3623633436`, its fourth absolute-difference row is `111111`, and its marked half-gap difference at sites 3 and 6 is 2−3≡2 (mod 3). It is the bottom-right accepted corner. It was the only exact occurrence of any of the nine named crown tapes on the 5,000,000 roots `271+2310j`, 0≤j<5,000,000 (last root 11,549,997,961).

Counting prescribed points that are individually prime but ignoring adjacency gives just one additional instance in that scan: top-right at root **7,685,641**. Here all eleven prescribed sites are prime, but offset 12 is an extra prime, 7,685,653. The actual half-gap tape is `32153633436`, not the corresponding crown tape, and its fourth row is `2002111`. Thus retaining all prescribed points need not preserve the arithmetic array even for this exact chart.

## Replay

Each root has residue 271 modulo 1155 and is odd. Offsets surviving divisibility by 3,5,7,11 are the following 16 (all other odd candidates in each interval are composite by those divisors; even candidates are composite by 2):

    0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78.

The sieve operates on the root index j rather than on every integer up to the last root. For each active offset, mark its unique divisible residue modulo each prime p≤√(last root+78) not dividing 2310, skipping the equality case when the candidate is p itself. This produces an exact 16-bit primality word at each root. A crown word is present if its 11 required bits are prime; it is consecutive exactly when the remaining five bits are composite. Independent trial division over every candidate in both reported intervals verified the complete lists and the extra site.

```js
const sweep=(N)=>{
const B=271,M=2310,A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],C=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const W=Array.from({length:40},(_,i)=>2*i).filter(t=>[3,5,7,11].every(p=>(B+t)%p));
const keys=A.flatMap(a=>C.map(c=>W.reduce((bits,w,i)=>bits+((a.includes(w)||c.includes(w))?2**i:0),0)));
const X=B+M*(N-1), cap=Math.floor(Math.sqrt(X+78)),mark=new Uint8Array(cap+1),bits=new Uint16Array(N),r=Array(9).fill(0),u=r.slice(),b=r.slice(),v=r.slice();
for(let p=2;p<=cap;p++)if(!mark[p]){
if(p*p<=cap)for(let z=p*p;z<=cap;z+=p)mark[z]=1;
if(M%p===0)continue;let z=1;while((z*M)%p!==1)z++; 
W.forEach((w,i)=>{let j=((p-(B+w)%p)*z)%p;if(j*M+B+w===p)j+=p;const flag=1<<i;for(;j<N;j+=p)bits[j]|=flag;});}
const all=(1<<W.length)-1;
for(let j=0;j<N;j++){let live=bits[j]^all;
for(let i=0;i<9;i++)if((live&keys[i])===keys[i]){u[i]++;if(!v[i])v[i]=B+M*j;if(live===keys[i]){if(!b[i])b[i]=B+M*j;r[i]++}}}
return {X,W,keys,r,u,b,v};};
const result=sweep(5000000);
if (result.r.join() !== "0,0,0,0,0,0,0,0,1" ||
    result.u.join() !== "0,0,1,0,0,0,0,0,1" ||
    result.b[8] !== 2420506051 || result.v[2] !== 7685641)
  throw Error("crown replay mismatch");
```

This verifies one edge of the six-edge arithmetic hexagon on consecutive primes. It does not realize the full hexagon, preserve an additive placement of six actual roots, or prove a Gilbreath bound.
