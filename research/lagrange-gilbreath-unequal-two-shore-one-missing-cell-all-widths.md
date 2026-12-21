# Unequal two-shore overlaps with one missing cell: all widths

[Euler's five-site example](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) is the first rung of an exact classification for any k×2 board with one missing cell. The [arithmetic cut card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/arithmetic-cut-rank-versus-parity-shadow.md) asks what has to stay marked: here the loss is localized to one residue chain, and only a particular kind of deletion survives the literal nonzero height test.

**Results.** There are 2[σ(k)+σ(k−1)+τ(k−1)−k] marked charts with k≥3 old shores and two new shores at length 2k−1, with the new two-shore column labels ordered by their index translation. Neither shore need be equally spaced. Exactly 2(k−1) of these normalized charts produce a nonzero binary third row. Every such chart places a single equal adjacent pair in an otherwise alternating two-shore tape. This is a count of marked charts, not of distinct unlabeled raw words.

On actual consecutive primes the longer alternating arm yields an unconditional slope restriction: **every odd prime ℓ≤ceil(k/2) smaller than the first prime must divide the two-shore slope T in half-prime units**. The seam gap equals T. In particular a cap H on the true half-gaps rules out this boundary mechanism whenever that primorial exceeds H. This bounds a particular local ambiguity, not all Gilbreath heights or the leading wall.

## Residue-chain classification

Let L=2k−1. The two affine slopes are distinct. Translate the residual levels and divide by the signed slope difference to obtain sets A and A+d whose union of marked cells covers each index 0,…,L−1, with exactly one unused cell. Take d>0 by ordering the two columns. A complete column shows all differences in A are integers, and a row present in both columns forces d to be an integer with 1≤d≤L−1. Adjust the additive origins so A itself is integral.

As multisets the two columns give [0,L−1] plus one extra copy of a site j. Along indices of each residue class mod d, the contributions from A are the lower ends of adjacent dimers. Every ordinary residue chain has even length; the one with the extra copy must have odd length. Write L=qd+r, 0≤r<d. The first r chains have q+1 sites and the rest q. Thus the only possibilities are:

- d divides k: the exceptional chain is residue d−1 and has length 2(k/d−1)+1 (including d=1);
- d>1 divides k−1: the exceptional chain is residue 0 and has length 2(k−1)/d+1.

Ordinary chains have a unique ordered dimer tiling. In an exceptional chain of length 2m+1, j must be one step before or after that chain, or a duplicate at one of the m odd-indexed sites (zero-based). Indeed the lower-end indicators satisfy a_t=1+1[t=j]−a_(t−1) on the occupied chain. Before an internal duplicate they alternate 1,0. At a duplicate the recurrence stays binary exactly at odd t, and thereafter the phase changes. A more distant outside j is isolated and cannot be covered by a dimer. At a duplicate one can keep either of its two incident cells. This gives exactly 2m+2 marks. Summing gives the stated divisor formula; it distinguishes the *two consecutive divisor ledgers*, not just a divisor count for k.

## What survives the literal read

At each occupied site i choose the column bit e_i∈{0,1}; the old level is a_i=i−d e_i, up to translation. Normalize old levels by their gcd of differences g. A normalized second row entry is therefore (d/g)|Δ²e_i|, and a normalized third row entry is (d/g) times an integer.

For d≥3 the regular residues contain two consecutive lower ends in the first layer, so g=1. For d=2 there are both odd and even lower ends and some two same-residue lower ends separated by 2 or 4. For k≥4, the regular chain has at least four sites and supplies a difference 4; for k=3 the exceptional three-site chain and its added copy supply the difference 2 or 4. Hence g=1 also for d=2. No nonzero third-row value can equal 1 in either case.

For d=1 an outside extra copy leaves all lower ends in an arithmetic progression of step two and the column tape alternating. Its third row vanishes. An internal duplicate places two consecutive indices in A, so g=1. Choosing which column to keep puts a single equal pair in the alternating e tape, on one side of the duplicate or the other. The values |Δ²e_i| are 2 except for the one or two triples crossing that equal pair, where they are 1. Their differences are binary and nonzero, even at either boundary when L≥5. Each of the k−1 possible internal duplicates gives two distinct marks, proving the assertion. In geometric language the unmarked product board does not record which side of the doubled site retains the seam; reading the literal curvature makes that seam visible.

## Prime consequence and a seven-site witness

In actual half-prime coordinates such a seam has x_i=T i+u+c e_i, with either sign allowed for c. The equal adjacent bits give an actual half-gap T, so T is a positive integer; any neighboring change of bit then shows c is integral too. Split at the equal pair so each arm is alternating. One arm has at least k sites, hence at least ceil(k/2) sites of a single index parity. On this subsequence the primes form an arithmetic progression of step 4T. If the displayed prime ℓ did not divide T, the first ℓ sites would exhaust the residues mod ℓ, contradicting primality above ℓ. The result concerns arbitrary c; the scan below fixes |c|=1.

The actual seven consecutive primes **53,59,61,67,71,73,79** have half-gaps 3,1,3,2,1,3. They fit a two-shore tape 0101101 at slope T=2 and the unequal four-shore tape 0022355 at slope 3 with the opposite sign. The literal third row in half-prime units is 0101. The ordered sieve below finds this as the first unit seven-site chart and finds no unit nine-site chart through 10,000,000. This is a bounded search; no exclusion above that endpoint or for other units is asserted.

## Replay

```js

const N=10_000_000;const mark=new Uint8Array((N>>1)+1);
for(let p=3;p*p<=N;p+=2)if(!mark[p>>1])for(let j=p*p;j<=N;j+=2*p)mark[j>>1]=1;
const P=[];for(let p=3;p<=N;p+=2)if(!mark[p>>1])P.push(p);
const g=P.slice(1).map((p,i)=>(p-P[i])/2),best=[];
for(let j=0;j<g.length;j++)for(let c of [-1,1]){
 let T=g[j],a=j-1,b=j+1,s=c;
 while(a>=0&&g[a]===T+s){s=-s;a--}s=-c;
 while(b<g.length&&g[b]===T+s){s=-s;b++}
 let len=b-a;
 for(let k=3;2*k-1<=len;k++)if(!best[k]){
  const i=Math.max(a+1,j-(2*k-3)); if(i+2*k-1>b+1)throw Error("width");
  best[k]={k,j:j-i,T,primes:P.slice(i,i+2*k-1)};
 }
}
console.log({total:P.length,best});```
