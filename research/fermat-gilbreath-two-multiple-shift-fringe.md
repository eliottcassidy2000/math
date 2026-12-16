# The shifted Gilbreath packet costs either one primorial or twice it

I independently ran the [three ten-prime packet certificates](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md), including all thirty recursive Lucas endpoints. The [separate gap audit](https://github.com/eliottcassidy2000/math/blob/c3c1c6f8735160bdfacb84f812e82a574803b027/research/gilbreath-shift-fifteen-two-prime-packets-independent-gap-audit.md) explains why stopping the search wheel early can work. This note addresses a different question, the shift needed *before* searching for a starting prime. It sharpens the [thirteen-multiple fringe bound](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md).

**Theorem.** For every length L ≥ 11, the least locally admissible positive shift is either P or 2P, where P is the product of the odd primes ≤ m=L−6. Both cases occur, and 2P really is needed at L=142. For m≥109 there is at most one fringe prime to test, in {m+1,m+2}. The two cases admit exact tests below. This does not prove a longer consecutive-prime packet or settle the conjecture.

Write the half-offsets h_j=T_j+ja, with T=(0,0,2,9,17,17,35,35,…) and 0≤j<L. If an odd prime p≤m does not divide a, the arithmetic tail fills every residue. If p divides a the head and tail together occupy only {0,2,9,17,35} modulo p, never all of an odd prime (check 3 and 5). Parity is harmless for physical offsets 2h_j. For p>m with a a unit, subtract 35+6a and divide by a. The tail becomes 0,…,m−1, and the six head residues become j−6+C_j/a, where C=(-35,-35,-33,-26,-18,-18). Thus a bad shift must supply each of the missing residues −1,−2,…,−(p−m) using head points. Hitting −k means a=C_j/(6−j−k). For p>109 the zero denominators cannot be used, since the matching numerators are nonzero.

There are only five nonzero-denominator ratios at k=1: B={−7,−35/4,−11,−13,−18}. For p>109, intersections of the k=1 and k=2 lists are exactly the rational coincidence −35/4, and none is in the k=3 list. Also B and 2B are disjoint mod p. To verify these uniformly, use integer cross determinants for pairs of ratios, the gcd of two cross determinants for triples, and cross determinants with doubled ratios for B∩2B. Their possible prime divisors above 7 are listed by the finite replay below. Therefore p≥m+3 cannot obstruct for m≥109. Of m+1,m+2 at most one is an odd prime. At p=m+1 the obstruction is exactly a∈B; at p=m+2 it is exactly a=−35/4. Neither bad set contains both x and 2x for p>109. Take a=P unless the unique fringe test rejects it; then a=2P passes. The shorter lengths are settled by the direct finite replay. For m=136, P≡124=−13 mod 137, so P fails and 2P passes.

The same normalized head/tail ledger also describes the other direction of the wheel: for an already fixed shift, a group of unresolved sites can all be prime locally iff it leaves at least one allowed start residue at every prime. At each prime this is an exact transversal obstruction across the unused start-residue classes, not a graph in general. This keeps the starting-prime conflicts distinct from the shift-fringe obstruction proved here. E.g. at shift 30 and L=11 the numbers of unused start residues at 3,5,7,11,13 are 1,2,1,4,5 respectively.

```js
const C=[-35,-35,-33,-26,-18,-18], H=C.map(c=>c+35);
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
const pair=k=>C.map((n,j)=>[n,6-j-k]).filter(([,d])=>d!==0);
const det=([n,d],[u,v])=>n*v-u*d;
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
const F=[new Set(),new Set(),new Set()];
function factors(B,n){if(!n)throw Error("unhandled rational coincidence");for(let p=11;p<=Math.abs(n);p++)if(prime(p)&&n%p===0)B.add(p);}
let exactTwo=[];
for(const x of pair(1))for(const y of pair(2)){
  const d=det(x,y);if(d)factors(F[0],d);else exactTwo.push(x[0]/x[1]);
  for(const z of pair(3))factors(F[1],gcd(d,det(x,z)));
}
for(const x of pair(1))for(const [n,d] of pair(1))factors(F[2],det(x,[n,2*d]));
if(exactTwo.join()!=="-8.75"||F.map(B=>[...B].sort((a,b)=>a-b).join()).join(";")!=="11,13,17,19,23,29,31,37,107;11,19,29,31,71,97,107;11,13,19,23,29,53,109")throw Error("fringe certificate");
const ps=Array.from({length:149},(_,i)=>i+2).filter(p=>p>2&&prime(p));
const P=m=>ps.filter(p=>p<=m).reduce((a,p)=>a*BigInt(p),1n);
const good=(m,a)=>ps.filter(p=>p>m&&p<=m+6).every(p=>{
  const b=Number(a%BigInt(p));return new Set(Array.from({length:m+6},(_,j)=>((H[j]??35)+j*b)%p)).size<p;
});
for(let m=5;m<109;m++)if(!good(m,P(m))&&!good(m,2n*P(m)))throw Error("small length "+m);
if(P(136)%137n!==124n||good(136,P(136))||!good(136,2n*P(136)))throw Error("sharpness");
```
