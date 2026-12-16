# The least locally admissible shift is always a primorial or its double

Extend the [certified shift-15 ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) and the [eleven-mark local calculation](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md). The k proposed offsets are
`E_j=2ja+T_j` for 0≤j<k, with T=(0,0,4,18,34,34,70,70,…).
Admissible means their residues omit a class at every prime. Let P be the product of **odd** primes ≤k−6.

**Theorem.** For every k≥11 the least positive admissible shift a is either P or 2P, whichever first passes. In particular shift **30 permits both eleven and twelve endpoints**, at offsets 0,60,124,198,274,334,430,490,550,610,670,730. It cannot permit a thirteenth endpoint in a packet starting above 7: the residues mod 7 exhaust all seven classes. The least shift for thirteen endpoints is 105. These are local results; they do not certify an actual eleven- or twelve-prime packet.

**Large-k proof.** If p is odd and p≤k−6, the tail j≥6 contains a full set of residues whenever p∤a. If p|a, the entire offset set has residues among {0,4,18,34,70}, which misses a class at every odd prime (check p=3,5 separately). Parity never obstructs. Primes p>k cannot obstruct, so only k−6<p≤k receive a second test.

For p>109 in that window put s=p−k+6 ∈{1,…,6}. When a is nonzero mod p, translate and divide offsets by 2a to get the consecutive tail indices 6,…,k−1. Its missing residues are 6−s,…,5. To cover a missing v, a must be one of the five rationals
`(70−T_j)/(2(j−v))`, 0≤j≤5 with j≠v, reduced mod p. For v=5 the five are −7, −35/4, −11, −13, −18. The intersection with v=4 is {−35/4}; including v=3 makes it empty. This small rational computation remains true mod p>109: every nonzero cross determinant between the v=5 list and the v=4 or v=3 list has prime factors ≤107. Thus only p=k−5 (five bad residues) or p=k−4 (one bad residue) can matter, and those consecutive numbers cannot both be primes in this range. None of the five rational residues is double another, even mod p>109 (the nonzero doubling determinants have factors ≤109). Therefore at least one of P and 2P passes. This applies from k=115 onward; the finite exact replay below covers the rest.

**Inverse clock.** If p>109 is the smallest odd prime not dividing a, the first inadmissible endpoint count is p+4 if a≡−35/4, p+5 if a lies in the other four residues above, and p+6 otherwise (congruences mod p). Smaller primes divide a, and any larger odd prime q has q≥p+2, making its earliest obstruction q+4≥p+6. Thus the same prime controls the first failure of the indefinitely growing tail.

Archive lenses: [the odd-slot phase cap](https://github.com/eliottcassidy2000/math/blob/ea874b85506a3d9cbf37aa943b77271f1c8e78b3/research/gilbreath-shift-fifteen-new-sharp-core-four-completions.md) keeps named deficits; [dyadic clock rank and noise](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md) separates the modulus from the read window; [mixed-radix orbit failures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/mixed-radix-tilt-subgroups-and-correlated-probe-failure.md) suggest holding all missing residues simultaneously rather than using a numerical density surrogate.

```js
const T=[0,0,4,18,34,34], mod=(a,p)=>(a%p+p)%p;
const E=(a,j)=>2*j*a+(T[j]??70);
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
const ps=Array.from({length:120},(_,i)=>i+2).filter(prime);
const pass=(a,k)=>ps.filter(p=>p<=k).every(p=>new Set(Array.from({length:k},(_,j)=>mod(E(Number(a%BigInt(p)),j),p))).size<p);
for(let k=11;k<115;k++){
 let P=ps.filter(p=>p>2&&p<=k-6).reduce((a,p)=>a*BigInt(p),1n);
 if(!pass(P,k)&&!pass(2n*P,k))throw Error(k);
}
const list=v=>T.flatMap((t,j)=>j===v?[]:[[70-t,2*(j-v)]]);
const cap=(D,n)=>{D=Math.abs(D);if(!D)return;for(let p=2;p<=n;p++)while(D%p===0)D/=p;if(D!==1)throw Error(D);};
for(const [a,b] of list(5)){
 for(const v of [3,4])for(const [c,d] of list(v))cap(a*d-c*b,107);
 for(const [c,d] of list(5)){const u=2*a*d-c*b;if(!u)throw Error("exact double");cap(u,109);}
}
if(!pass(30n,12)||pass(30n,13)||!pass(105n,13))throw Error("small shifts");
```
