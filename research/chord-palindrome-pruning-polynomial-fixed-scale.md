# Exact finite pruning at every fixed multiple of the gap scale

After the [third-band plateau](./chord-palindrome-third-band-pruning-plateau.md), further bands may mix many shared sites. There is an exact alternative to cataloguing them one by one: for each fixed T, the entire conflict graph at distances below T·2^(m−2), after dropping isolated addresses, can be constructed in time polynomial in m. The full balanced address bank has binom(2m−1,m−1) entries. This procedure returns the exact optimum number of deletions for any requested threshold D≤T·2^(m−2), including conflicts between nonconsecutive counts.

## Locality in address space

Take length 2m half-words of weight m with first bit 1, m≥2, and put q=2^(m−2). Use the [exact carry law](./chord-disk-palindromic-intercept-binary-monotonicity.md) and [pivot coordinates](./chord-palindrome-balanced-sharp-rounding-distance.md)
```
L 0 1^a 0^b → L 1 0^(b+1) 1^(a−1),  a≥1,b≥0.
```
Write z for L without its leading bit. A neighboring gap below D forces all of:
```
a+b ≤ C,          6z+2 < D,          wt(z)=m−a−1,
C = ceil(log2(1+T))+2.
```
The pivot-crossing drop alone is at least 6z+2. For a≥2, just the even-address increments to its right cost at least 3(2z+1)2^(2a+b−2)≥3·2^(a+b−1)q, as shown in the sharp rounding theorem. For a=1,b≥1, the first increment costs at least 6(z·2^(b+1)+2^(b−1))+2 ≥ 6q·2^b when m≥3, since z≥q−1. At m=2 one can either use the direct two-word solution or the same stated coarse cutoff, since a+b≤2. The unit case is included trivially. This proves the screening. It is safe for small or noninteger T as well, with integer D.

Now z fits in m+C bits, and has exactly m−a−1 ones. Enumerate it by the missing bits: the number in a full m+C-bit row is at most binom(m+C,C+a+1), polynomial for fixed T. Restrict to the physical prefix length |L|−1=2m−a−b−2 and pad leading zeros as necessary. Generate the named pair, calculate its exact count difference, and keep it only if below D. The exponentially large balanced address list is never generated; the bit length of each exact count is O(m). A sequential Horner read for H on the palindrome gives O(m) big-integer operations per surviving candidate.

## Full threshold graph, including triangles and larger cliques

A nonadjacent conflict cannot cross an adjacent gap ≥D, by strict binary monotonicity. Sort the enumerated adjacent edges by address, and take their connected runs (the preceding edge's right endpoint equals the next edge's left endpoint). All conflicts are confined to these runs; add a pair exactly when its count distance is <D. A plateau of the kind seen in the third band is thus retained, not treated as two independent edge deletions.

Within a run, scan the counts in decreasing order. Keep its first count, and then keep the next count at least D below the last retained one. This greedy is optimal: the maximal count may replace the first in any feasible separated subsequence without violating any lower comparison; then induct. Unlisted single vertices need no deletions. Sum deletions over runs to obtain the exact cost. Monotonicity in D allows binary search over an entire fixed band. Both equal collars preserve the result.

The transfer to the [cap-14 adaptive read frontier](./gilbreath-cap14-adaptive-extra-read-tradeoff.md) is the insistence on the full conflict component rather than separate pair losses; the palindrome graph is a sorted distance graph so it needs no liar-state dynamic program. [Moore hexagon overlap](./moore-hexagon-overlap-and-exact-five-unchanged-pins.md) is a distinct shared-contact calculation, while the [rare-doubling dyadic rate](./gilbreath-rare-doubling-certified-dyadic-rate-signs.md) is a foil where the scale window alone does not make the test a positive count.

```js
function* words(h,k,s=""){if(!h){if(!k)yield s;return}if(h>k)yield*words(h-1,k,s+"0");if(k)yield*words(h-1,k-1,s+"1");}
const rev=s=>[...s].reverse().join("");const comp=s=>s.replace(/./g,d=>1-d);
function H(s){let a=0n,r=0n,p="0";for(const c of s){if(c==="0")r+=a+BigInt(p==="1");a=2n*a+BigInt(c==="1");p=c}return r;}

function screen(m,D,T){
  const L=Math.ceil(Math.log2(1+T))+2,q=1n<<BigInt(m-2);
  let edges=[];
  for(let a=1;a<=m-1;a++)for(let b=0;a+b<=L;b++){
    const p=2*m-a-b-1;if(p<1)continue;
    const len=Math.min(p-1,m+L),k=m-a-1;
    if(k>len)continue;
    for(const s of words(len,k)){
      const z=BigInt("0b"+(s||"0"));if(6n*z+2n>=D)continue;
      const l="1"+s.padStart(p-1,"0");
      const v=l+"0"+"1".repeat(a)+"0".repeat(b);
      const w=l+"1"+"0".repeat(b+1)+"1".repeat(a-1);
      const x=H(v+rev(v)),y=H(w+rev(w));if(x-y<D)edges.push([v,w,x,y]);
    }
  }
  edges.sort(([a],[b])=>a.localeCompare(b));
  let removes=0,head=null,last=null;
  for(const [v,w,x,y] of edges){
    if(v!==last)head=x;
    if(head-y<D)removes++;else head=y;
    last=w;
  }
  return [edges.length,removes];
}
for(let m=5;m<=8;m++)for(const T of [3,9,21,22,32,50,100]){
  const D=BigInt(T)*(1n<<BigInt(m-2));
  const scores=[...words(2*m,m)].filter(s=>s[0]==="1").map(s=>H(s+rev(s)));
  let expected=0,x=scores[0],E=0;
  for(let j=1;j<scores.length;j++){if(scores[j-1]-scores[j]<D)E++;if(x-scores[j]<D)expected++;else x=scores[j];}
  const [e,r]=screen(m,D,T);if(e!==E||r!==expected)throw [m,T,e,E,r,expected];
}
```
The replay compares the screened and full greedy costs for m=5,...,8 and seven thresholds through 100q. The theorem is a finite algorithm for each fixed T, not a uniform complexity claim as T increases, and does not establish general Chan–Pak coverage.
