# The prime-realized theta needs only four additive guards

The [six actual consecutive-prime blocks of the mixed-phase theta](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md) give Z/3, but the six observed root phases do not form an additive array. The exact phase repair changes two cells. Independently, the same six tape types have a sharp **four-guard / ceiling-23** simultaneous additive CRT lift to 66 linear forms, improving the [five-guard larger panel](https://github.com/eliottcassidy2000/math/blob/5d59c4876a7366e4212639461b17a0193fae83dc/research/gauss-gilbreath-full-phase-five-guard-224-tuple.md) when only this theta is needed. The six actual blocks are unconditional; simultaneous fixed-phase primality of the 66 forms remains conditional.

## Exact phase repair

Use the tape order and array from the actual-prime theta note. Let A_ij be the allowed residues modulo 2310 for which no retained offset has a wheel divisor. A root-phase chart is additive precisely when its top-minus-bottom difference d is the same in all three columns. Counting the compatible pairs in each column and multiplying gives
```
d mod 2310     0     420   1320  1740
placements    48       4     48     4
least edits    2       3      2     4
```
No other d occurs. The observed column differences are 1320,420,0. Their differences vanish mod 2,3,5, but the first column alone changes at 7 and the second alone at 11. One edit cannot repair both mismatches. Of the six minimum two-edit charts, four have d=0, and two have d=1320. In particular both observed unusual top residues can be retained and copied to the corresponding bottom cells, rather than forcing all six phases back to 271.

## Four-guard fixed-wheel lift

Now pin all six cells at 271 mod 2310. In that phase the five unwanted wheel offsets per cell are
```
12 18 40 42 76 | 12 18 36 46 76 | 12 18 40 46 76
 6 12 40 42 76 |  6 12 36 46 76 |  6 12 40 46 76
```
At the four guard primes (13,17,19,23), take the following row-then-column phase vectors:
```
 (1,9, 1, 6)   (2,5, 1,10)   (2,5, 1, 6)
 (1,9,13, 6)   (2,5,13,10)   (2,5,13, 6)
```
Top minus bottom is (0,0,7,0) modulo these primes. No retained offset is struck; the union of hits covers each list of five. In the bottom middle cell the only safe double strike by any p>11 is p=17 hitting 12 and 46. Indeed a double strike requires p to divide a pair difference and direct division by candidate primes up to 37 suffices. No triple strike is possible there. Thus at least four distinct extra primes are required and 17 is indispensable for a four-guard lift in this fixed-wheel model. The fourth prime above 11 is 23, so the exhibited ceiling is sharp. For other primes up to 66 choose a common safe phase (the union of retained offsets is a subset of the 16 wheel sites). CRT gives additive roots and common slope, and additive multiples of the modulus can separate all six intervals. Every omitted integer is forced composite for large parameters. For primes above 66 the 66 retained forms cannot screen out every residue.

## Exact replay

```js
const W=2310,P=[2,3,5,7,11], Q=[13,17,19,23],
 U=["3263453436","3263615436","3263435436","5423453436","5423615436","5423435436"],
 R=[1591,691,271,271,271,271],
 G=[[1,9,1,6],[2,5,1,10],[2,5,1,6],[1,9,13,6],[2,5,13,10],[2,5,13,6]];
const V=U.map(w=>{let a=[0];for(const c of w)a.push(a.at(-1)+2*+c);return a}),
 Z=Array.from({length:W},(_,i)=>i),
 A=V.map(v=>Z.filter(r=>v.every(x=>P.every(p=>(r+x)%p)))),
 O=Z.slice(0,79).filter(x=>P.every(p=>(271+x)%p)),
 B=V.map(v=>O.filter(x=>!v.includes(x)));
const H={};for(const d of Z){
 let n=0,b=7,c=0;
 const S=[0,1,2].map(j=>A[j+3].filter(y=>A[j].includes((y+d)%W)));
 for(const a of S[0])for(const u of S[1])for(const v of S[2]){
   n++;let t=[a,u,v],k=t.reduce((s,y,j)=>s+ +(y!==R[j+3])+ +((y+d)%W!==R[j]),0);
   if(k<b){b=k;c=0;}if(k===b)c++;
 }if(n)H[d]=[n,b,c];
}
if(JSON.stringify(H)!=='{"0":[48,2,4],"420":[4,3,2],"1320":[48,2,2],"1740":[4,4,2]}')throw Error("phase counts");
V.forEach((v,i)=>{
 if(v.some(x=>Q.some((p,k)=>(x+G[i][k])%p===0)))throw Error("retained strike");
 if(B[i].some(x=>!Q.some((p,k)=>(x+G[i][k])%p===0)))throw Error("uncovered");
 if(i<3 && Q.some((p,k)=>(G[i][k]-G[i+3][k]+p)%p!==[0,0,7,0][k]))throw Error("additivity");
});
let hit=[];for(let p of [13,17,19,23,29,31,37])for(let r=0;r<p;r++)
 if(V[4].every(x=>(x+r)%p) && B[4].filter(x=>(x+r)%p===0).length>=2)hit.push([p,r]);
if(JSON.stringify(hit)!=="[[17,5]]")throw Error("double-strike cutoff");
```
