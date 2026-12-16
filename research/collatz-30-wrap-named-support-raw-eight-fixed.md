# Raw calibration costs one fixed read on the 30-wrap named-support bank

In the first 30-wrap Petersen layout of the [third-strip sieve](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md), allow one report per chosen support, drawn from the eleven surviving Petersen edge supports and the four triples in the [support-only game](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md). A hidden table is any lower or upper order at one of ten scales. The goal is to identify which pentagon contains its scale despite one wrong bit. **The best fixed bank with those support constraints needs eight reads on either rail, not seven.** This is a constrained statement: [singleton-support banks](https://github.com/eliottcassidy2000/math/blob/d1e75c53f91a1755fb139c561c22abe4d4e909c6b/research/fermat-collatz-six-raw-parity-reads-and-petersen-third-endpoint.md) and [off-strip votes](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md) are deliberately not competing here.

## Physical certificate on infinitely many roots

Use affine orders [a,b,d] from the support-only note, replacing d with 12(a−b)−d on rail 1227. Set M=M0+371712t, with M0=223017 on rail 297 and 148683 on rail 1227. The rows below give [flip mask, raw 20-bit mask, slope numerator, constant product, first coordinate]. The product is constant + (slope numerator / 242)·371712t; the second coordinate is product divided by the listed prime. Raw bits mean quotient parity, i.e. residue parity XOR the known product parity. Indices 0…9 are lower orders and 10…19 upper orders. All coordinates fit in the common square since the first coordinates exceed the wrap cap and P<31M.
```
[[297,"21294692924786","39181802686993",[[18,798489,2772,2554615,"37"],[36,389464,6864,6325741,"41"],[72,960481,4752,4379332,"43"],[96,825157,5616,5175574,"47"],[260,539402,4576,4217161,"53"],[386,642032,7392,6812356,"59"],[520,257779,2376,2189692,"61"],[768,948382,6336,5839177,"67"]]],[1227,"29870312128398","39181802686993",[[18,798489,2772,1703107,"37"],[36,389464,6864,4217221,"41"],[72,960481,4752,2919610,"43"],[96,825157,5616,3450448,"47"],[260,539402,4576,2811481,"53"],[386,642032,7392,4541626,"59"],[520,257779,2376,1459810,"61"],[768,948382,6336,3892825,"67"]]]]
```
Each rail entry is [rail, t, period, rows]. Exact BigInt substitution at the given representatives gives the same eight raw masks on both rails. Arbitrarily adding positive multiples of the CRT period preserves divisibility and the wrap positions because the offsets are fixed and inequalities against distinct slopes only separate further. For shore mask 242 and its complement, the minimum cross-class distance on the eight rows is at least three; opposite-class words therefore cannot share any one-fault transcript.

## Exhausting the named support choices

At a shared rational slope, away from its own wrap boundaries, each site's quotient is fixed for sufficiently large M. Sort **both** endpoints of every active strip of that slope and inspect the successive elementary intervals with the usual half-open convention. All other sites' quotient parities are constant across that offset sweep. Zero-width boundaries introduce no new words. This gives the following menu of quotient-parity masks indexed by flip mask. The menus agree between the two reflected rails, although offset order changes. Every elementary interval used admits an integer point on its common root progression; allowing non-product points is a relaxation suitable for the lower bound. Distinct slopes can no longer share a product when the root is sufficiently large, so this covers the named masks under the common cap.
```
{"3":[205003],"5":[929678],"9":[225493],"18":[317732,798489,842532],"36":[389464,489978],"48":[218341],"72":[435681,960481],"96":[825157],"208":[904098],"260":[539402],"386":[642032],"520":[11779,257779],"530":[318244],"584":[959969],"768":[595269,948382]}
```
In the shore order 55,109,203,242,391,484 the fixed minima in this raw menu are 10,9,9,8,10,10. A search picks no more than one raw option per flip mask. Its three bitsets are the cross-class pairs still requiring at least one, two, or three additional disagreements. At a query with disagreement mask w, those pairs decrement the deficit; all others stay in place. The minimum is attained physically for shore 242 by the eight-cell certificate above. It is not a global raw-read or adaptive lower bound.

```js
function fixed(bank,A,limit){
 const pp=[];for(let i=0;i<20;i++)if(A>>(i%10)&1)for(let j=0;j<20;j++)if(!(A>>(j%10)&1))pp.push([i,j]);
 const rows=Object.entries(bank.all).map(([mask,vs])=>Object.keys(vs).map(r=>[+mask,+r,pp.reduce((m,[i,j],k)=>(((r>>i)^(r>>j))&1)?m|(1n<<BigInt(k)):m,0n)]));
 const all=(1n<<BigInt(pp.length))-1n,suf=Array(rows.length+1).fill(0n);for(let i=rows.length-1;i>=0;i--)suf[i]=suf[i+1]|rows[i].reduce((a,x)=>a|x[2],0n);
 const trail=[];function go(i,k,x,y,z){if(!z)return trail.slice();if(!k||i+k>rows.length||z&~suf[i])return null;
 for(const r of rows[i]){const w=r[2],xx=x&~w,yy=(y&~w)|(x&w),zz=(z&~w)|(y&w);trail.push(r.slice(0,2));const a=go(i+1,k-1,xx,yy,zz);if(a)return a;trail.pop();}
 return go(i+1,k,x,y,z);}
 return go(0,limit,all,all,all);
}
```
To invoke the replay, set bank.all to the displayed menu with each value array replaced by an object keyed by its raw masks (values unused). Test fixed(bank,shore,k) for k=7 through 10. The common root lift is the same [linear CRT product construction](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md) as in the separate [33-wrap bank](https://github.com/eliottcassidy2000/math/blob/af29d22d96e9acf78d2d4d9e682bbd77e9bac2b3/research/collatz-literal-petersen-one-triple-at-33-wraps.md).
