# Sharp spacing jitter for mixed Gilbreath packet trains

Continue the [two-packet seams](https://github.com/eliottcassidy2000/math/blob/c7183fb982050a4bc42f08ad53bb03a0403a266a/research/gilbreath-six-gap-packet-sharp-two-packet-seams.md) and the [equal-stride repeat tax](https://github.com/eliottcassidy2000/math/blob/589e03b8dcc66c8cffb5a47b55bc6c8efa02195f/research/gilbreath-repeated-packet-primorial-width-tax.md). Let A denote the certified six-gap shift-3 packet, and B the shift-6 packet in its six- or seven-gap version. Write the starts as s+2(jD+δ_j), with s odd and D a positive integer chosen large enough for the packets to be disjoint. Price the peak-to-peak jitter max δ−min δ, in half-gap units. Label a packet by type A or B regardless of whether B was extended.

For a mixed word of exactly two packets the minimum local jitter is **0**. For a mixed word of three or more packets it is **2** precisely for a single switch with both constant runs of length at most three. It is **3** for every other mixed word. In particular **no mixed word of length at least three fits equal spacing**, and arbitrarily long words do fit with just two type-dependent phases (0 and 3 half-units). These are admissibility results, not unconditional claims about infinite families of primes.

## Obstruction and construction

In half coordinates the offsets are A={0,3,8,18,29,32,53} and B={0,6,14,27,41,47,71,77}; deleting 77 gives the shorter B. Modulo 3 each misses only residue 1, while modulo 5 A misses only 1 and B only 3, independently of that deletion. To preserve one common missing residue the normalized starts must therefore satisfy
```
jD + δ_j = u + 3·1_(type B) mod 15
```
for a single u. Three distinct indices at the start of a mixed triple cannot satisfy this at zero jitter: with two types some two of the three share a class, which makes D=0 mod 15 whether the equal types are adjacent or at distance two. Every longer mixed word contains a mixed triple. In fact width one also fails: the second finite difference of the type label on a mixed triple is ±1 or ±2; multiplied by 3 its absolute least residue is 3 or 6, while the jitter second difference has absolute value ≤2.

At width two normalize δ_j to [0,2]. The values jD mod 15 must all lie in six consecutive residues: the two type ranges of three residues each meet end-to-end. For length at least seven, an orbit of length 15 gives too many distinct residues. The only other nontrivial orbit lengths are 3 and 5, each of which runs outside any six consecutive residues. The constant orbit cannot host both types. For lengths two through six, the short check below enumerates the possible jitter from the displayed congruence. It also checks sufficiency by allowing D independently at every other relevant odd prime; CRT then realizes all the selected D residues simultaneously and permits arbitrarily large D.

For width three, use δ_A=0, δ_B=3. The union A∪(3+B) is itself admissible, checked at 3,5,7,11,13 (larger primes cannot be covered by 15 marks). Take D divisible by every odd prime up to eight times the number of packets. This proves the construction for every finite word, even with arbitrary choices of the shorter B. Finally, as in the [single-prefix full-cover argument](https://github.com/eliottcassidy2000/math/blob/663085370e15e2ecd5ce0288e44f17169a6a2284/research/littlewood-gilbreath-six-seven-eight-shift-wheel.md), allocate a fresh prime larger than the total span to each interior even offset to be cleared, and take the common prime start odd. This leaves an admissible tuple and would realize each chosen train under Dickson's conjecture. The much stronger unconditional task of finding such a train is separate.

## Exact finite replay

```js
const A=[0,3,8,18,29,32,53],B=[0,6,14,27,41,47,71,77],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const m=(x,p)=>(x%p+p)%p, all=(n)=>Array.from({length:n},(_,i)=>i);
const marks=(w,J,d,p)=>new Set([...w].flatMap((e,j)=>(e==='A'?A:B).map(x=>m(x+J[j]+j*d,p))));
for(const p of [3,5,7,11,13])if(new Set(A.concat(B.map(x=>x+3)).map(x=>x%p)).size===p)throw Error('two-phase union');
function test(w){
 for(let span=0;span<=2;span++)for(const D of all(15))for(const u of all(15)){
  const J=[...w].map((e,j)=>m(u+(e==='B'?3:0)-j*D,15));
  if(J.some(x=>x>span))continue;
  if(P.filter(p=>p>=7&&p<=8*w.length).every(p=>all(p).some(d=>marks(w,J,d,p).size<p)))return span;
 }
 return 3;
}
for(let k=2;k<=6;k++)for(let n=1;n<(1<<k)-1;n++){
 const w=all(k).map(i=>n>>i&1?'B':'A').join('');
 const expected=k===2?0:(/^(A{1,3}B{1,3}|B{1,3}A{1,3})$/.test(w)?2:3);
 if(test(w)!==expected)throw Error(w);
}
```
