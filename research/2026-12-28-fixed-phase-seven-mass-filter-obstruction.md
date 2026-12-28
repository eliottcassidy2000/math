# All-exponent seven-mass obstruction on one fixed nonlocal rotation phase

## Statement
Let R=2187/2048, beta=155/4096+sqrt(2)/2^32. Begin with half-circle tape 1_[0,1/2)(-n beta), apply the three binary-legal filters E^4+E^22-E^26, E^5+E^18-E^23, E^8+E^11-E^19. The resulting tape has 21 circular components and density 1/2. There is **no integer polynomial P with P(1)=1, coefficient l1 mass at most 7, and |P(R)|<1 that preserves binarity of this output**. Thus a fourth contracting filter on that phase requires coefficient mass >=9. This is not an ordinary Collatz statement, nor exclusion at a different phase.

Earlier trinomial and five-mass independent peer replays: [normalized trinomial certificate](https://github.com/eliottcassidy2000/each-problem/commit/6181b813a694d947b8f528b7ac05ff3a062fb13e); [local phase obstruction and independent infinite legal library](https://github.com/eliottcassidy2000/math/commit/48938f7c5f343321f6ca59663d70fa492c60c53f); [finite factor parity barrier](https://github.com/eliottcassidy2000/math/commit/a33ec0862dee0e638621bbb3a2293095e6508d78). The new efficient proof is a partial-occupancy prune, not enumerating all seven-mass contracting candidates.

## Exact all-exponent branch
Strip the common monomial (shifting the binary tape preserves legality, and contraction of original implies contraction of normalized). Represent coefficients by signed unit terms, in descending exponent order; repeats of the same sign allowed, opposite signs at identical sites already cancel. P(1)=1 and mass 7 imply four positives and three negatives. Let normalized offsets from the leading exponent be 0=k1<=...<=kj=k. Partial value q/M^k at R^-1, where M=2187,D=2048, q is integer; remaining signed copies r. If next offset h>=k, the final value in this scale has absolute value < (D/M)^L, where L>=h is the total normalized span. Remaining terms contribute at most r(D/M)^h. Necessarily |q|M^(h-k)<(r+1)D^h. Since q cannot vanish (rational-root theorem; the primitive partial polynomial has coefficient magnitude <=4, whereas denominator is 2048 or 2187), this is a finite interval in h, ending at its first failed inequality. Update q to q M^(h-k) +/- D^h. At leaf L, original normalized value q/D^L and test |q|<D^L.

## Strong pruning using exact rational midcell samples
At each of 4096 midpoints of the grid, the current signed partial output T is an integer. With p positives and n negatives remaining, final binary occupancy is impossible unless -p<=T<=1+n at every sample. This is necessary even if future shifts are arbitrarily large; each unseen term is binary at that point. Pruning does not assume future shifts share the rational grid. For known offsets <=512, all queried sample values coincide with the rational rotation masks: cumulative exponent magnitude is <=580; 580 sqrt(2)/2^32 <1/(2*4096). Each rational boundary lies on a grid edge. We apply partial shifts in the negative offset direction and rotate the whole output at the end; binary legality on the circle is translation-invariant. For irrational rotation, any nonbinary open interval is visited, so failure at a midpoint proves non-legality on tape. The sampled points are strictly away from endpoints of the partial terms. Even if a future term lands exactly on a wall at a midpoint, its half-open value is 0 or 1; and a finite step function with all standard half-open intervals agrees with its right-hand limit.

Represent occupancy at all midpoints by disjoint bitsets for values -3 through 4. Insert a signed shifted mask by splitting each level into on/off bits, then discard branches with a forbidden level. **No branch reaches the 512 implementation fence**: capHits=0. Thus every unpruned prefix terminates by the strict algebraic gap inequality before the fence, and every pruned prefix is impossible at any future exponent. Unlike a bounded search this excludes arbitrary exponents. Exact partial node counts and pruning receipts:
```json
{
  "cap": 512,
  "visits": [
    2,
    118,
    3596,
    91466,
    42144,
    66,
    0
  ],
  "pruned": [
    0,
    0,
    0,
    0,
    1936137,
    706143,
    574
  ],
  "capHits": 0,
  "maxSpan": 0,
  "contracted": 0,
  "found": []
}
```
Sign-separated five-mass check independently recovers 216576 total shapes, 109188 positive, 107388 negative; 20557 with repetitions, max span270, no legal outputs. (Mass1: a monomial cannot contract; mass3 excluded by cited normalized replay.)

## Replay
```js
function search7(cap=512){
 const M=2187n,D=2048n,mp=[1n],dp=[1n];for(let j=1;j<=cap;j++){mp.push(mp[j-1]*M);dp.push(dp[j-1]*D)}
 const N=4096,mask=(1n<<4096n)-1n,rot=(x,k)=>{k=BigInt(((k*155)%N+N)%N);return ((x<<k)|(x>>(4096n-k)))&mask};let x=(1n<<2048n)-1n;for(let [a,b,c] of [[4,22,26],[5,18,23],[8,11,19]])x=rot(x,a)^rot(x,b)^rot(x,c);
 const rots=Array.from({length:cap+1},(_,j)=>rot(x,-j));let visits=Array(7).fill(0),pruned=Array(7).fill(0),branches=0,found=[],capHits=0,maxSpan=0,contracted=0;
 // partial occupancy exactly in categories -3..4, shifted by +3. All output bits correspond to rational midcell samples.
 function add(A,b,s,p,n){
   let C=Array(8).fill(0n),other=mask^b;
   for(let i=0;i<8;i++)if(A[i]){C[i]|=A[i]&other;if(i+s>=0&&i+s<8)C[i+s]|=A[i]&b;else if(A[i]&b)throw Error("category overflow")}
   for(let i=0;i<3-p;i++)if(C[i])return null;
   for(let i=5+n;i<8;i++)if(C[i])return null;
   return C
 }
 function loop(st,q,k,p,n,A){
   visits[st.length-1]++;let r=p+n;if(!r){if(q> -dp[k]&&q<dp[k]){contracted++;maxSpan=Math.max(maxSpan,k);found.push({terms:st.map(([j,s])=>[k-j,s]),num:String(q),den:String(dp[k])})}return}
   for(let j=k;j<=cap;j++){
      let partial=q*mp[j-k];if((partial<0n?-partial:partial)>=BigInt(r+1)*dp[j])break;
      if(j===cap)capHits++;
      let last=st[st.length-1][1],b=rots[j];
      if(p&&(j!==k||last===1)){let C=add(A,b,1,p-1,n);if(C)loop(st.concat([[j,1]]),partial+dp[j],j,p-1,n,C);else pruned[st.length]++}
      if(n&&(j!==k||last===-1)){let C=add(A,b,-1,p,n-1);if(C)loop(st.concat([[j,-1]]),partial-dp[j],j,p,n-1,C);else pruned[st.length]++}
   }
 }
 let A=Array(8).fill(0n);A[3]=mask;loop([[0,1]],1n,0,3,3,add(A,x,1,3,3));loop([[0,-1]],-1n,0,4,2,add(A,x,-1,4,2));
 return {cap,visits,pruned,capHits,maxSpan,contracted,found:found.slice(0,20)}
}
console.log(search7(512));
```

## Transfer
The finite-prefix grammar/cap proof keeps physical phase marks and scalar evaluation separate. The occupancy feasibility strip is a signed version of sparse carry-window bounds and exact named cover feasibility: it can refute continuation long before completing the candidate. A finite sparse coefficient mass has finitely many normalized contracting words, by the descending branch inequality whenever coefficients' rational-root denominator obstruction applies. A scalar contraction alone remains insufficient to build a positive physical orbit or an infinitely renewable filter chain.
