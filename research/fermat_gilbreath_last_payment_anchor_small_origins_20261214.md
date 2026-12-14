# An anchored 1 kills every low-origin zero-cost tail after its payment deadline

**Finite certificate for all origins through height 15** on the first 1,048,576 actual half-gaps, through prime 16,290,089. It needs 96 full shallow rows and a small directly evaluated initial wall triangle. It is not a first-failure-only criterion, nor a proof of the infinite version.

Use [Gauss’s row gcd invariant](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), [Euler’s first-failure strip](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), and compare [Shannon’s independent marked divisor plateau deadline envelope through height 12](https://github.com/eliottcassidy2000/math/blob/98e0924f08198ffe891d22a460dc2f0844e256c0/research/gilbreath_marked_divisor_plateau_deadline_envelope_20261214.md). Shannon additionally tests the entering/exiting residue of a plateau; this simpler scan relaxes that constraint and uses one actual anchored 1 after the last permitted payment. Neither result assumes lower origins are the only possible ones.

## Mark a real plateau, not a long run of zeros somewhere else

A positive integer cell has one larger parent. Along its path forward, its height drops by the skipped sibling's nonnegative height. Suppose height u is entered at row r, and stays at u for k steps. Its final support within row r consists of k+1 entries, all multiples of u, and contains a genuinely marked entry equal to u. Proof: from the marked singleton, a skipped sibling of height zero forces the newly added endpoint to be zero modulo u. It is the only unknown input mod u, so it propagates to the corresponding skipped cell up to sign. This is also the usual gcd identity iterated along the same route.

Define L(r,u) as the longest consecutive run of multiples of u anywhere in row r containing a height-u entry, or zero if none does. If a new positive payment follows that plateau, its birth row t satisfies r+1 <= t <= r+L(r,u). The next positive height is a strict decrease. Therefore for origins bounded by K, forward-propagate every allowed pair (birth row r, current height u>=3). At row one initialize u<K (the first skipped raw gap is positive). Whenever a state is alive, schedule each lower height v>=3 at every potential new birth row in the interval. Also record the upper bound on the final positive payment, which cannot be made from a height below 3 if the arrival is orange. Keeping the smallest origin cap permitting each state lets all cap values be certified with the same passes over the rows. No claim of sharpness is needed for this relaxation.

The diagonal anchor is what converts this time bound into an exclusion. If **all** positive payments have occurred by row B, and the hypothetical orange wall arrival of height h>=2 is at depth d>=a>=B, then the *full* row-B support of the final wall cell is divisible by h. Indeed this is the zero-toll plateau induction starting from its height-h ancestor in row B. All subsequent wall positions in this cone, including the earlier address a, must be divisible by h. A measured 1 at a is impossible. Check the finite earlier wall directly. There is no assumption that other sources could not feed an earlier orange cell: the anchor is an exact integer 1 at one named position, not a black bit possibly concealing a 3.

## Consecutive-prime replay

| Origin cap K | Latest possible positive payment (upper bound) | Measured wall 1 at depth |
|---:|---:|---:|
| 5 | 26 | 27 |
| 6 | 34 | 34 |
| 7 | 48 | 48 |
| 8 | 60 | 63 |
| 9 | 67 | 67 |
| 10,11 | 80 | 81 |
| 12 | 87 | 88 |
| 13,14 | 97 | 98 |
| 15 | 105 | 105 |

The anchor for cap 15 ends at prime 593. The replay examines the actual first 1,048,576 half-gaps and only needs full rows through depth 96; earlier wall values are checked directly. No candidate height above 15 is screened by this cap. No claim is made of a better finite verification of Gilbreath than existing bigger full-array checks. This is a constructive certificate on where small origins *cannot* feed an orange, even if a larger origin were present.

For an infinite proof of any tier using this method, one must bound the marked plateau lengths at the required shallow rows on the actual infinite tape, or compare their spatial position with a moving anchored wall 1. Stronger local models permit long divisible plateaus, and a finite maximum is not an asymptotic one.

```js
function cert(N=1048576,L=17000000,cap=15,maxR=240){
const sv=new Uint8Array((L+1)>>1);for(let x=3;x*x<=L;x+=2)if(!sv[x>>1])for(let j=(x*x)>>1;j<sv.length;j+=x)sv[j]=1;
const P=new Int32Array(N+1);let k=0;for(let x=3;x<=L&&k<=N;x+=2)if(!sv[x>>1])P[k++]=x;
if(k!==N+1)throw Error("too few primes");
const g=Int32Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2),x=g.slice();
const reach=Array.from({length:maxR+1},()=>new Int32Array(cap).fill(32767));
for(let u=3;u<cap;u++)reach[1][u]=u+1;
const lastPay=new Int32Array(cap+1);lastPay[3]=1;
const maxBirth=new Int32Array(cap+1);
let frontier=1,computed=0;
for(let r=1;r<=frontier;r++){
 for(let j=0;j<N-r;j++)x[j]=Math.abs(x[j+1]-x[j]);computed=r;
 for(let u=3;u<cap;u++){
   const need=reach[r][u];if(need>cap)continue;
   let longest=0,len=0,mark=0;
   for(let j=0;j<N-r;j++){
      const v=x[j];if(v%u){if(mark&&len>longest)longest=len;len=0;mark=0;}else{len++;if(v===u)mark=1;}
   }
   if(mark&&len>longest)longest=len;
   if(!longest)continue;
   lastPay[need]=Math.max(lastPay[need],r+longest);maxBirth[need]=Math.max(maxBirth[need],r);
   if(u>3){
     frontier=Math.max(frontier,r+longest);
     if(frontier>maxR)throw Error("maxR exceeded");
     for(let t=r+1;t<=r+longest;t++)for(let v=3;v<u;v++)reach[t][v]=Math.min(reach[t][v],need);
   }
 }
}
const Q=Math.min(N,Math.max(...lastPay)+128),y=g.slice(0,Q),ones=[];
for(let i=0;i<Q;i++){if(y[0]>1)throw Error("early orange");if(y[0]===1)ones.push(i);for(let j=0;j<Q-i-1;j++)y[j]=Math.abs(y[j+1]-y[j]);}
const table=[];let pay=0,born=0;
for(let G=3;G<=cap;G++){
 pay=Math.max(pay,lastPay[G]);born=Math.max(born,maxBirth[G]);
 const anchor=ones.find(i=>i>=pay);if(anchor===undefined)throw Error("no anchor");
 table.push({G,born,lastPositiveAtMost:pay,anchor,anchorPrime:P[anchor+1]});
}
return {N,lastPrime:P[N],computed,table};
}
console.log(cert());
```

## Extended cap: 26 without reading the whole triangle

Running the identical code as `cert(1048576,17000000,26,240)` certifies all raw origins through **26**, with 133 full rows, last possible positive payment 137, and the actual 1 at depth 138 (ending prime **811**). The same tape was used, so this is a wider source tier, not a longer prime prefix or an infinite exclusion. For cap 15 the 96-row resource bound still holds; intermediate caps 17–18 use 105 rows, caps 19–23 use 122, and caps 24–25 use 124. Their certified last-payment bounds are respectively 115, 126, and 128. This agrees with the smaller-tier independent envelope but uses the weaker transition condition and a single actual wall 1 after the deadline, rather than checking separate marked prefixes on every active birth row.
