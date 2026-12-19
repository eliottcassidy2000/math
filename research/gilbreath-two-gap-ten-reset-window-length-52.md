# The two-gap-ten reset regime lasts at most 52 gaps

In a consecutive-prime window above 31, suppose all gaps are at most ten, and each block of 25 gaps has at most two gaps of ten. Then there are **at most 52 gaps in the window**. The bound is sharp under Dickson's conjecture. This complements [the depth-24 binary reset](https://github.com/eliottcassidy2000/math/blob/526f41b68f09fa01a4e28b995b00b871318295f3/research/weil-gilbreath-two-gap-tens-binary-reset-depth-24.md): one statement gives the maximum window length, the other the depth where its integer update becomes exactly binary. This uses the [cap-eight wheel ceiling](https://github.com/eliottcassidy2000/math/blob/a5156fe2f22fcca36d8f986ba81d9f721c93fbfb/research/gilbreath-cap-eight-sharp-wheel-run-ceiling.md) and differs from [the unrestricted cap-ten and one-ten spacing bounds](https://github.com/eliottcassidy2000/math/blob/4574b9b240e54853202f9d4c60375d576291fa76/research/cauchy-gilbreath-gap-ten-sharp-wheel-spacing.md).

## Wheel restriction and optional deletions

All its primes survive the wheel through 19. Fill the interval between the first and last marked prime with every wheel survivor. No wheel gap can exceed ten. Every wheel gap of ten must also be a marked gap of ten, with the same endpoints: any covering marked gap is already at least ten, so equality forces the endpoints. Consequently if three wheel gap-tens have first and last gap indices differing by at most 24, the three marked indices differ by at most 24 as well. They cannot occur in a window of at least 25 marked gaps under the hypothesis. This forces the entire wheel interval to obey the two-ten rule. The converse is not assumed: deleting survivors can create new tens or decrease the index separation between old ones.

The wheel's longest such interval through 19 has 55 vertices. It has two length-55 intervals, four of length 54, and eight of length 53, counting distinct starts modulo the wheel. For a hypothetical 54-prime window, enumerate all 54-point selections keeping the endpoints of a wheel interval of size 54 or 55, and recheck the actual selected gaps. There are 36 valid selections by starting residue and position set. Modulo 23 rules out 34 and modulo 31 rules out the other two: their offsets cover every residue at the corresponding prime. Any larger window contains a 54-prime subwindow, proving the upper bound.

For 53 marked points there are 302 spacing-compatible selections; 268 die at 23, 28 more at 31, and six survive all prime moduli. For example at wheel start 321931 the surviving offsets are
```
0,10,12,16,18,22,30,36,42,46,52,58,60,70,78,82,88,96,102,106,108,112,120,126,130,136,142,148,150,156,162,166,172,180,186,190,192,198,208,210,220,228,232,238,246,250,256,262,268,276,280,282,288
```
To realize these as an admissible set of linear forms in a single parameter, fix the start to 321931 mod the wheel through 19. Add a distinct guard prime greater than 288 for each unmarked interior offset and force that offset to vanish mod its guard. The CRT conditions preserve every marked point at the guard primes. At the remaining small primes the marked offsets omit a residue, and primes above 53 cannot be covered by 53 offsets. Dickson would give infinitely many simultaneous prime values; the guards ensure consecutivity for sufficiently large starts. No actual 53-prime window is claimed.

The exact loop below builds wheel survivors in increasing order. During the scan lo is the least allowed initial vertex of a window ending at the current vertex. A gap exceeding ten resets it; when a third ten arrives within 25 gaps it must move just past the earliest of the three. Thus a single doubled wheel counts boundary-crossing intervals without truncating them. In the second step, endpoint-preserving deletion is exhaustive because the filled wheel interval is defined by the two selected endpoints.
```js
let W=1,R=[0];
for(const p of [2,3,5,7,11,13,17,19]){
 const T=[];
 for(let j=0;j<p;j++)for(const x of R)if((x+j*W)%p)T.push(x+j*W);
 R=T;W*=p;
}
const n=R.length,get=i=>R[i%n]+Math.floor(i/n)*W;
let lo=0,ten=[],max=0,C={53:[],54:[],55:[]};
for(let i=0;i<n+54;i++){
 const d=get(i+1)-get(i);
 if(d>10){lo=i+1;ten=[];}
 if(d===10){
   ten.push(i);
   if(ten.length===3){if(i-ten[0]<=24)lo=Math.max(lo,ten[0]+1);ten.shift();}
 }
 if(lo<n)max=Math.max(max,i+2-lo);
 for(const L of [53,54,55])if(i+2-lo>=L&&i+2-L<n){
   const s=get(i+2-L);
   C[L].push(Array.from({length:L},(_,j)=>get(i+2-L+j)-s));
 }
}
console.log(max,Object.values(C).map(a=>a.length));
function valid(B){
 const t=[];
 for(let i=1;i<B.length;i++){
  const d=B[i]-B[i-1];if(d>10)return false;
  if(d===10){t.push(i);if(t.length>=3&&i-t.at(-3)<=24)return false;}
 }
 return true;
}
for(const L of [54,53]){
 let ct=[0,0,0,0];
 function take(A,i,B){
  if(B.length===L-1){
   const T=[...B,A.at(-1)];if(!valid(T))return;
   ct[0]++;
   const bad=[23,29,31,37,41,43,47,53].find(p=>p<=L&&new Set(T.map(a=>a%p)).size===p);
   if(bad===23)ct[1]++;else if(bad===31)ct[2]++;else if(!bad)ct[3]++;else throw Error(bad);
   return;
  }
  const left=L-1-B.length;
  for(let j=i;j<A.length-left;j++)if(A[j]-B.at(-1)<=10)take(A,j+1,[...B,A[j]]);
 }
 for(let K=L;K<=55;K++)for(const A of C[K])take(A,1,[0]);
 console.log(L,ct);
}
```
