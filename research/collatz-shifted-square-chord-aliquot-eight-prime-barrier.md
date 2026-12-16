# The reverse aliquot edge of the shifted 3–4–5 chord needs eight primes

The [shifted-square chord](https://github.com/eliottcassidy2000/math/blob/88a43f09fa16d169f4a8b0ea4d62d0fe9e3bb064/research/littlewood-collatz-shifted-square-chords-signed-47-wedge.md) has endpoints 16n² and 9n². The [older square-sum atlas chart](https://github.com/eliottcassidy2000/abstract-structures/blob/ae68cfbd5b254a0f81887edcf21efb852519a7d9/concepts/guarded-computation/collatz-two-rail-square-sum-chord-cap-and-88-receipt.md) distinguishes a square sum, a shared residue, and an actual meeting. An aliquot edge is a fourth test and must not be inferred from the other three.

The forward aliquot edge 16n²→9n² is impossible by the five divisors n²,2n²,4n²,8n²,16n². The reverse edge 9n²→16n² requires sigma(9n²)=25n². It is impossible for even n because the divisor sum of a square is odd. Here is a further restriction: **any odd solution needs at least eight distinct primes dividing 9n²**. No claim is made that such a solution exists or that all larger supports are impossible.

## Exact exclusion of the seven-prime supports

Write N=9n². Its abundancy index would be 25/9; compare the [abundancy-index framework](https://cs.uwaterloo.ca/journals/JIS/VOL10/Holdener/holdener7.pdf). For each support S, sigma(N)/N is strictly less than the product of p/(p−1) over S. The six smallest odd primes give too small a product. With seven primes, even the best six small factors leave the largest prime below 344. Enumerating increasing seven-prime supports containing 3 and passing the strict product test gives 91 possibilities. All contain 5, so sigma(N) may not have any prime factor outside S.

A positive squared prime power p^e, with e even, must have sigma(p^e) supported in S. Apply [Zsigmondy's primitive-divisor theorem](https://zenodo.org/records/2131326) to p^(e+1)−1. Here p is odd and e+1 is odd and at least 3, so none of the exceptions applies. A primitive prime q must appear in sigma(p^e) and has multiplicative order ord_q(p)=e+1. Consequently each admissible exponent is of the form ord_q(p)−1 for some q∈S other than p. This is a finite order list, not a guessed exponent cap. For each exponent, strip the primes of S from the exact divisor sum and reject any remainder above one. In 61 supports only one prime has any admissible exponent; in 7 only two; in 19 only three; and in 4 only four. None can realize all seven prime powers.

## What this means on a square-parameter ascent

The chord scale is n=2^(3(k−i−2)/2) 3^(i+1)r. An odd n occurs only at the final chord, when i=k−2. Thus even that last candidate needs r with at least seven distinct primes other than 3. It also has a substantial 5-adic bill. If p^e divides N exactly, v₅(sigma(p^e)) can be positive only for p≡1 mod 5 (because e+1 is odd), and there it is exactly v₅(e+1) by lifting the valuation. The total across these primes is 2+2v₅(n). Each contributor has exponent at least two in r, and a single contribution of valuation at least two requires exponent at least twelve in r.

If 5 does not divide n, the smallest support-and-exponent product with two contributing primes uses 11 and 31 at exponent two, and the five smallest other allowed non-3 primes 7,13,17,19,23. Replacing a marked contributor by a smaller allowed one can only decrease the product, including when it swaps roles with a support prime. A sole high-valuation contributor already contributes an extra factor at least 11^11 compared with squarefree support, giving a larger bound. Hence **r≥78,610,490,959**. If 5 divides n, at least four valuation units are needed. Either one supplier has extra factor at least 11^11, or four distinct suppliers give an extra factor at least 11·31·41·61. Combining with the seven smallest possible non-3 support primes gives **r≥31,710,457,723,945** in this case. These are necessary arithmetic size bounds, not realizability assertions.

```js
const primes=Array.from({length:342},(_,i)=>i+2).filter(x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;}).filter(x=>x>2);
const I=S=>S.reduce(([a,b],q)=>[a*BigInt(q),b*BigInt(q-1)],[1n,1n]);
const above=S=>{const [a,b]=I(S);return 9n*a>25n*b;};
function ord(p,q){let x=p%q,k=1;while(x!==1){x=x*p%q;k++;}return k;}
let cnt=0, viable=0, hist={}, witnesses=[], furthest=[];
function explore(S,idx){
 if(S.length===7){
  if(!S.includes(5))throw Error('external 5');cnt++;
  let L=S.map(p=>[...new Set(S.filter(q=>q!==p).map(q=>ord(p,q)).filter(m=>m>1&&(m&1)))].flatMap(m=>{
   let b=BigInt(p),x=(b**BigInt(m)-1n)/(b-1n),recv=[];
   for(let q of S){let n=0,Q=BigInt(q);while(x%Q===0n){x/=Q;n++;}recv.push(n);}
   return x===1n?[[m-1,recv]]:[];
  }));
  let sz=L.filter(a=>a.length).length;hist[sz]=(hist[sz]||0)+1;
  if(sz<7){if(sz>=6)furthest.push({S,L});return;}viable++;
  function val(i,E,V){
   if(i===7){if(V.every((v,j)=>v===E[j]+(S[j]===5?2:S[j]===3?-2:0)))witnesses.push([S,E]);return;}
   for(const [e,vs] of L[i])val(i+1,E.concat(e),V.map((v,j)=>v+vs[j]));
  }
  val(0,[],S.map(()=>0));return;
 }
 for(let j=idx;j<=primes.length-(7-S.length);j++){
  if(!above(S.concat(primes.slice(j,j+7-S.length))))break;
  explore(S.concat(primes[j]),j+1);
 }
}
if(above(primes.slice(0,6))||above(primes.slice(0,6).concat(344)))throw Error('cutoff');
explore([3],1);
if(cnt!==91||viable!==0||JSON.stringify(hist)!=='{"1":61,"2":7,"3":19,"4":4}')throw Error('scan');

```

The signed 47 table contact may still occur with small r. These exclusions say it does not make the shifted chord an aliquot edge there, and say nothing about eventual Collatz descent.
