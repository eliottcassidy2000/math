# The exceptional mixed Fermat puncture needs at least 23 tight pairs

**Proved, using a finite mandatory-bank count and Füredi's fractional matching theorem.** At 68,400 wrong replies, consider an exceptional two-puncture large-prime bank and a feasible small bank with **203, 204, or 205 total slots**, including the 21 mandatory ones. If fewer than **23** adjacent small-phase pairs have distance exactly 44 in its two relaxed rectangles, the two large slots can be restored and two optional small slots deleted. Its total then ties a full-large bank rather than strictly improving on the full-large optimum. This sharpens the [previous 22-pair necessary condition](https://github.com/eliottcassidy2000/math/blob/fbfa1af081d6e680a59083490df17400cc316a5d/research/fermat_mixed_ceiling_no_puncture_within_one_20261214.md) at 205 and also reaches the newly exhibited full-large width of 203. It does not exclude exceptional banks with at least 23 such pairs or prove a new global optimum.

## Dualize a pair cover

Call a pair of small phases *tight* if its relaxed adjacent rectangle has demand 44 and its actual distance is 44. As in the restoration argument, a pair of optional slots is undeletable precisely when both slots separate a common tight phase pair. Thus failure of restoration means all optional-slot pairs are covered.

Transpose the incidence. The vertices of a hypergraph are tight phase pairs, and each optional slot contributes the set of vertices it separates. Two slot edges must intersect. Repeated edges are allowed: they come from different named slots. There are n=s−21 optional slots. A tight pair cuts at most 42 of them because the mandatory bank separates at least twice in every adjacent rectangle. Each optional slot is in at least five tight pairs, as a vertex in its edge can account for at most 41 other optional slots.

The exact mandatory distance-two counts in adjacent rectangles 0–1, 1–2, 2–3, 3–0 are **9,6,11,10**. The exceptional relaxed rectangles are opposite in that list, so at most 20 of their tight pairs can have mandatory debit two. Every other tight pair cuts at most 41 optional slots. If there are at most 22 tight pairs, their total optional incidence is therefore at most **922 = 22·41+20**.

## Why a projective plane appears

At least **6n−922** slot edges have size exactly five: all remaining ones need six or more incidences. Even at n=182 this is 170. Weight every such five-edge by 1/42, aggregating coincident edges on the simple support. Each tight vertex receives weight at most one. The five-uniform support is intersecting and has fractional matching number greater than four, since 170/42>4. Hence [Füredi's theorem](https://www.renyi.hu/~furedi/PUBS3/furedi_007_cca1981_fractional_matchings.pdf), §2 with matching number 1 and p=0, forces a projective plane of order four among these edges.

Every optional slot edge hits every one of the plane's 21 lines. A subset of at most six plane points which hits all lines must contain a line: if a line meets it in three or four points, a missing point on that line has four other lines through it, requiring four points off the line. At most three are available. If no line meets it in more than two, six points meet at most 30−15=15 distinct lines (each pair accounts for one repeated incidence and there are no triple incidences). With fewer points the count is also below 21. Therefore any slot edge not containing a plane line has at least seven points altogether.

Consequently at most floor((922−5n)/2) optional slots fail to contain a line. For n=182,183,184 this forces respectively **176,180,183** line-containing slots.

## A 42-per-point plane cannot host 175 of those slots

If there were at least 175, choose exactly 175 and select one contained line per slot. Regard the lines as a multiset, and let c_L be each line's multiplicity, d_x the induced degree at point x, and δ_x=42−d_x≥0. The sums satisfy
```
sum_x δ_x = 21·42−5·175 = 7,
sum_(x in L) δ_x = 5·42−(175+4c_L) = 35−4c_L.
```
The line identity uses intersection one between different lines and intersection five of a line with itself. Each line deficit is a nonnegative integer congruent to three modulo four, hence at least three. Their sum is at least 63, but exactly 5·7=35, because every point is on five lines. Contradiction. In particular at most 174 line-containing slots fit. This contradicts the three forced counts and completes the restoration test.

The result transposes a full named pair-cover matrix, not its histogram. The projective plane is forced inside the small-bank incidence of a hypothetical sparse obstruction; it is not an assertion that actual Fermat phases form that plane. Slot identities and the rectangle split are essential.

## Mandatory-bank replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];


const p=2521,S=new Uint8Array(p);for(let y=0;y<p;y++)S[y*y%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S));
const w=U.map(x=>A.reduce((z,k,j)=>z|((x[k>>5]>>>(k&31)&1)<<j),0));
const low=[0,0,0,0],two=[0,0,0,0];
for(let a=0;a<1260;a++)for(let b=(a+1)%4;b<1260;b+=4){
 const d=pop(w[a]^w[b]);if(d<2)low[a%4]++;if(d===2)two[a%4]++;
}
if(low.some(Boolean)||two.join()!=="9,6,11,10")throw Error("mandatory adjacent histogram");
const b=22*41+Math.max(two[0]+two[2],two[1]+two[3]);
const checks=[203,204,205].map(s=>{
 const n=s-21, light=6*n-b, withLine=n-Math.floor((b-5*n)/2);
 if(Math.ceil((n-1)/41)!==5||light<=4*42||withLine<=174)throw Error("incidence obstruction");
 return {s,light,withLine};
});
console.log({two,b,checks});
```
