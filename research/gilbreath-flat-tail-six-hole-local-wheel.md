# The full local wheel for a flat-tail Gilbreath packet

[Kaczynski certified three shift-15 packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) and found the [next local shift 30 for eleven endpoints](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md). Continue that particular template by a constant normalized tail. This is not a claim that primes have that tail, nor an assumption of actual prime realization.

For L≥11 endpoints write the physical offsets as 2(ja+b_j) for 0≤j<L, where b_j is the prefix 0,0,2,9,17,17 followed by 35 forever. Set P_L=product of the odd primes at most L−6. All locally admissible a are multiples of P_L. For **L≥113** the exact additional rule is:

- If p=L−5 is prime, reject a modulo p in the five classes −7, −35/4, −11, −13, −18.
- If p=L−4 is prime, reject only −35/4 modulo p.
- Otherwise there is no extra restriction.

At most one clause can be active because those two integers are consecutive. The least admissible shift is in fact always **P_L or 2P_L**, for every L≥11. Off the two shifted-prime sequences above, the minimum is exactly P_L once L≥113. For 11≤L≤146 the doubling cases are precisely **11, 12, 16, 21, 22, 42, 58, 88, 142**. This sharpens the concurrent [factor-13 bound](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md).

## Six named holes

If p≤L−6 is odd and does not divide a, the last L−6 terms alone cover every residue. If p divides a, the five possible values 0,2,9,17,35 do not cover it: for p=3 they use two classes, for p=5 they use three, and otherwise there are fewer than p values. Parity is harmless and p>L cannot be saturated by L endpoints.

Thus only L−6<p≤L with p not dividing a is left. Put g=p−(L−6)∈{1,…,6}. Subtract 6a+35 and divide by a; the tail occupies 0,…,L−7, leaving precisely the holes −1,…,−g. For a hole −t, the six head terms fill it iff at least one j=0,…,5 satisfies
 
    b_j−35 = (6−j−t)a (mod p).

So forbidden nonzero shifts are the intersection of g named sets, one per hole. For p>265 no determinant comparing two of these six-by-six ratios can vanish modulo p unless it vanishes over Q: the absolute cross determinants comparing the first row to any later row are at most 265. Over Q, the first row is the five classes displayed above; its intersection with the second row is {−35/4}; its intersection with both the second and third is empty. The finite exact replay below tightens 265 to 107 for all three assertions (including first-row cardinality), and gives all lower exceptional primes. For g≥3, the only possible exceptional primes above 5 are 13,19,29,31,71,97,107 at g=3, and 71 at g=4; there are none at g=5,6. The normalized expression also directly recovers the next local shift a=30 at L=11, rather than treating a=15's failure modulo 7 as a universal roadblock.

To prove the factor-two bound, for a single forbidden nonzero class P_L and 2P_L cannot both hit it. For the five classes R in the first row, none are twice another over Q. The largest absolute nonzero cross determinant comparing 2R to R is 140. For L>146 any active fringe prime exceeds 140, so it cannot exclude both P_L and 2P_L. The replay handles L≤146, including the small primes where more than one clause is active.

## Control on what remains arithmetic

For a locally admissible (L,a), all interior odd sites can be forced composite by a finite CRT if size of stride is no object. Give each unmarked even offset a private distinct prime larger than the whole interval and demand it divide that site. No chosen prime divides the difference between that offset and a marked endpoint. Choose an odd start and any locally allowed small-prime residues. Along this new progression the marked linear forms are still admissible: a prime dividing the stride misses all endpoints by construction; a prime outside the stride rules out exactly the same number of residues as before. A prime-tuples conjecture for these admissible linear forms would then produce infinitely many actual packets; admissibility alone does not. The private-cover argument explains why the computational problem is about choosing the stride, not merely existence of a composite interior cover. For empirical work the partial wheel leaves useful freedom, exactly as the three certified shift-15 starts show.

```js
const head=[0,0,2,9,17,17], d=head.map(x=>x-35);
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
function bad(p,g){
 return Array.from({length:p-1},(_,i)=>i+1).filter(a=>
  Array.from({length:g},(_,i)=>i+1).every(t=>
   d.some((z,j)=>(z-(6-j-t)*a)%p===0)));
}
const expected=[[13,1],[19,1],[29,18],[31,18],[71,9],[97,64],[107,18]];
const primes=Array.from({length:264},(_,i)=>i+2).filter(prime);
const E3=primes.filter(p=>p>5&&bad(p,3).length).map(p=>[p,...bad(p,3)]);
if(JSON.stringify(E3)!==JSON.stringify(expected))throw Error("depth-three exceptions");
if(primes.filter(p=>p>5&&bad(p,4).length).join()!=="71")throw Error("depth four");
if(primes.some(p=>p>5&&bad(p,5).length))throw Error("depth five");
for(const p of primes.filter(p=>p>107)){
 if(bad(p,1).length!==5||bad(p,2).length!==1||bad(p,3).length)throw Error("large wheel");
}
function ok(L,a){
 for(let p=3;p<=L;p+=2)if(prime(p)){
  if(p<=L-6&&a%p!==0)return false;
  if(p>L-6&&bad(p,p-L+6).includes(a%p))return false;
 }
 return true;
}
const mins=[];
for(let L=11;L<=16;L++){let a=1;while(!ok(L,a))a++;mins.push(a);}
if(mins[0]!==30)throw Error("shift thirty");
if(mins.join()!=="30,30,105,105,105,210")throw Error("small minima");
const doubled=[];
for(let L=11;L<=146;L++){
 let P=1n;for(const p of primes)if(p>=3&&p<=L-6)P*=BigInt(p);
 const pass=k=>primes.filter(p=>p>L-6&&p<=L).every(
   p=>!bad(p,p-L+6).includes(Number(P*BigInt(k)%BigInt(p))));
 if(!pass(1)){if(!pass(2))throw Error("factor two"); doubled.push(L);}
}
if(doubled.join()!=="11,12,16,21,22,42,58,88,142")throw Error("doubling list");
console.log(mins,doubled);
```

The six-hole normalization retains the individual head terms until the intersection is computed. Counting occupied classes without their labels cannot tell which nonzero shift closes the boundary.
