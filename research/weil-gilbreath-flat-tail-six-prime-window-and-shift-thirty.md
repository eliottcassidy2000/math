# A six-integer prime window for flat-tail Gilbreath packets

Continue the [shift-15 certified packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) and their [eleven-endpoint search setup](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md). Put
```
F = (0,0,4,18,34,34,70),  e_j(a)=F[min(j,6)]+2aj,  0<=j<L.
```
Local admissibility means these offsets do not occupy every residue at any prime. It neither demands prime endpoints nor excludes interior primes.

## Exact window and asymptotics

Let B_L be the product of odd primes p≤L−6, with the empty product equal to one. Every locally admissible a must be divisible by B_L: if p does not divide a, indices j≥6 give at least p consecutive steps of a nonzero modular progression. Conversely, for a multiple of B_L, only primes in **(L−6,L]** need testing, at most six integers. Primes p>L cannot have all their residues covered, p=2 is harmless, and an odd prime dividing a sees only {0,4,18,34,70}. This set misses a residue mod 3 and mod 5 and has fewer than p values for p≥7.

For each window prime p with p not dividing a, normalize by subtracting 70 and dividing by 2a mod p. The tail occupies j=6,…,L−1 mod p, and admissibility asks that at least one of its complementary residues not be hit by the six explicit normalized head marks. Thus the window is an exact test even if some of the head residues collide. For fixed a, if p₀ is the least odd prime not dividing a, the longest locally admissible prefix has between p₀−1 and p₀+5 endpoints. The lower bound is p₀−1, not p₀, because the head can already fill all residues at length p₀; at length p₀+6 the tail alone fills them.

The least acceptable a_L lies between B_L and the odd primorial through L. Their logarithms differ by at most 6 log L. By the prime number theorem log a_L=(1+o(1))L. This is an exponential charge in the half-gap shift even before demanding that endpoints be prime or adjacent. It does not give a uniform upper bound on run length relative to the actual source height.

| Endpoints L | Least locally admissible a |
|---:|---:|
| 7 | 3 |
| 8 | 6 |
| 9 | 12 |
| 10 | 15 |
| 11 | 30 |
| 12 | 30 |
| 13 | 105 |
| 14 | 105 |
| 15 | 105 |
| 16 | 210 |
| 17 | 1155 |
| 18 | 1155 |
| 19 | 15015 |
| 20 | 15015 |
| 21 | 30030 |
| 22 | 30030 |
| 23 | 255255 |
| 24 | 255255 |

In particular **a=30 is already admissible for twelve endpoints**: append the physical offset 730 to the published eleven-endpoint slate. At a=30 the thirteenth endpoint is impossible by local admissibility: append 790 and every residue mod 7 is used. The next locally admissible shift for thirteen endpoints is 105. These are only local gates.

## Exact early-wheel frontiers for a=30

Given an odd start S, ignore the trivial even composites. In half-offset units h, a wheel choice at odd prime p deletes h≡−S/2 mod p and must avoid the named half-offset endpoints. The consecutive odd interior counts are 325 and 354 for L=11 and 12. The entries below give minimum number of unresolved odd sites over the entire wheel with that prime cutoff, and number of attaining physical CRT start classes.

| Cap | 11 endpoints (unresolved, classes) | 12 endpoints (unresolved, classes) |
|---:|---:|---:|
| 3 | 213, 1 | 232, 1 |
| 5 | 168, 1 | 183, 1 |
| 7 | 143, 2 | 155, 1 |
| 11 | 128, 1 | 140, 5 |
| 13 | 115, 1 | 127, 4 |
| 17 | 105, 1 | 117, 2 |
| 19 | 98, 2 | 109, 10 |
| 23 | 91, 2 | 101, 2 |

At cap 23, one optimum uses excluded half-offset residues (1,3,3,9,1,9,7,5) for 11 endpoints; for 12 it is (1,3,3,4,5,9,13,2). In particular the uniquely best 12-endpoint opening at cap 7 does not require that later primes retain a uniquely best choice. The table counts all histories separately; it is not a deduplicated beam.

```js
const F=[0,0,4,18,34,34,70];
const P=Array.from({length:199},(_,i)=>i+2).filter(n=>{
 for(let p=2;p*p<=n;p++) if(n%p===0) return false; return true;
});
const ok=(L,p,a)=>new Set(Array.from({length:L},(_,j)=>
 (F[Math.min(j,6)]+2*j*Number(a%BigInt(p)))%p)).size<p;
for(let L=7;L<=200;L++){
 const B=P.filter(p=>p>2&&p<=L-6).reduce((x,p)=>x*BigInt(p),1n);
 const Q=P.filter(p=>p>2&&L-6<p&&p<=L);
 let a=B; while(!Q.every(p=>ok(L,p,a))) a+=B;
 if(!P.filter(p=>p<=L).every(p=>ok(L,p,a))) throw Error("suffix test");
 console.log(L,String(a));
}
for(const L of [11,12]){
 const E=Array.from({length:L},(_,j)=>F[Math.min(j,6)]/2+30*j);
 const I=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(h=>!E.includes(h));
 const Q=P.filter(p=>p>2&&p<=23), z=Q.map(()=>[Infinity,0]);
 const opts=Q.map(p=>Array.from({length:p},(_,a)=>a)
  .filter(a=>E.every(e=>e%p!==a)).map(a=>I.reduce((m,h,i)=>
   h%p===a?m|(1n<<BigInt(i)):m,0n)));
 const pop=n=>{let q=0; while(n){n&=n-1n;q++}return q;};
 function go(i,U){
  if(i===Q.length)return;
  for(const M of opts[i]){
   const V=U&~M,k=pop(V);
   if(k<z[i][0])z[i]=[k,0];
   if(k===z[i][0])z[i][1]++;
   go(i+1,V);
  }
 }
 go(0,(1n<<BigInt(I.length))-1n); console.log(L,Q,z);
}
```

Three archive mechanisms to distinguish: the [marked subgroup pin](https://github.com/eliottcassidy2000/math/blob/e57917446581ce650a64e42a383770e92a2c604f/research/weil-gilbreath-multiplier-subgroups-physical-start-crop.md) keeps a common physical start rather than choosing arbitrary phase separately; the [AMM reduced coordinate](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/amm12592-allR-family-hunt-boxeph.md) illustrates solving the flat bulk without searching for a witness; the [MC3 guards](https://github.com/eliottcassidy2000/abstract-structures/blob/d254bcc516e21289a4963849f389db176f8edfc5/abstract-concepts/mc3-invisible-ghosts-are-exact-height-guards.md) illustrate why unresolved marks must be retained rather than replaced by a total. At shift 30 the twelve-endpoint search is now a specific finite target; this note does not claim even one such actual packet.
