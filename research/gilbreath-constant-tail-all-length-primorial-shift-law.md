# Least admissible shifts for the constant-tail endpoint family

Starting from the [certified ten-prime packets and the eleven-mark shift](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md), extend the given offsets by continuing the plateau at 70. Thus for L marks use T_j+2ja, 0≤j<L, where T=(0,0,4,18,34,34,70,70,...). This is a specified all-length extension. Local admissibility means that the marks do not exhaust all residue classes at any prime; this is not a prime-endpoint certificate.

**Theorem.** For L≥115 put M equal to the product of odd primes at most L−6. The least positive admissible half-gap shift is either M or 2M. To decide which, check at most one prime, namely whichever of L−4 or L−5 is prime, if either. The multiplier is 2 exactly when:

- p=L−4 is prime and M≡−35/4 mod p; or
- p=L−5 is prime and M lies in {−7,−35/4,−11,−13,−18} mod p.

If neither condition holds, the multiplier is 1. In particular, whenever prime p forces a doubling at length p+4, it also forces it at length p+5. The first lengths at least 115 that double, through length 1000, are 142, 321, 322 and 354.

## Proof

At any odd p≤L−6 the tail is at least p consecutive steps, so it fills every residue if a is a unit. This forces M|a. Conversely when p|a, only the five constants 0,4,18,34,70 remain. They cannot fill p≥7 and direct reduction excludes filling 3 or 5. Parity is automatic, and primes larger than L cannot be filled. Thus only primes in (L−6,L] matter, and for them a=0 mod p is always allowed.

Write d=L−p at a transitional prime, so 0≤d≤5. The tail with a nonzero step misses exactly the residues corresponding to indices j=d,...,5 mod p. A prefix index i covers such a missing mark exactly when a(i−j)≡D_i mod p, with D=(35,35,33,26,18,18). Hence the forbidden slopes are the intersection, over j=d,...,5, of the five-element ratio lists D_i/(i−j), i≠j. Over Q these intersections are empty for d≤3, contain only −35/4 for d=4, and give the five displayed values for d=5.

For p>265, equality between two distinct rational entries cannot be introduced by reduction: the largest absolute cross numerator |D_i(i′−j′)−D_i′(i−j)| is 265. The same bound covers comparing a doubled candidate against another in either surviving row; no nonzero forbidden slope has its double forbidden. For 113≤p≤265 the finite replay below verifies both the intersection and the no-double property directly. If L≥115, every transitional prime is at least 113. As L−4 and L−5 are consecutive and larger than 2, at most one can be prime. Thus M either passes, or 2M passes the sole remaining obstruction and is necessarily the next possible shift.

At short length, the direct residue check gives L=11,12 with a=30; at L=13,14,15, a=105. These are admissible shifts, not claims about actual packets. Under the prime k-tuple conjecture each admissible finite packet here could be made consecutive: assign a fresh prime larger than the entire span to each interior odd position, combine the chosen congruences, then apply the conjecture to the endpoint forms on that progression. No such conjecture is required for the local theorem.

```js

const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const D=[35,35,33,26,18,18];
const bad=(a,p,d)=>Array.from({length:6-d},(_,i)=>i+d).every(j=>D.some((z,i)=>(a*(i-j)-z)%p===0));
let checks=0;
for(let p=113;p<=265;p++)if(prime(p))for(let d=0;d<=5;d++)for(let a=1;a<p;a++){
 const expected=d===4?(4*a+35)%p===0:d===5?[7,11,13,18].some(x=>(a+x)%p===0)||(4*a+35)%p===0:false;
 if(bad(a,p,d)!==expected||bad(a,p,d)&&bad(2*a%p,p,d))throw Error("finite reduction");
 checks++;
}
const prefix=[0,0,4,18,34,34];
const esc=(a,L,p)=>new Set(Array.from({length:L},(_,j)=>((prefix[j]??70)+2*j*a)%p)).size<p;
let pp=Array.from({length:1000},(_,i)=>i+2).filter(prime), examples=[];
for(let L=11;L<=1000;L++){
 const M=pp.filter(p=>p>2&&p<=L-6).reduce((m,p)=>m*BigInt(p),1n);
 const test=k=>pp.filter(p=>p>2&&p<=L).every(p=>esc(Number((M*BigInt(k))%BigInt(p)),L,p));
 let k=1;while(!test(k))k++;
 if(L>=115){
   const p=[L-4,L-5].find(prime);
   const expected=p&&bad(Number(M%BigInt(p)),p,L-p)?2:1;
   if(k!==expected)throw Error("minimum");
 }
 if(L<=22||L>=115&&k===2&&examples.length<20)examples.push([L,k]);
}
console.log({checks,examples});

```
