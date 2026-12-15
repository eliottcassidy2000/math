# One marked XOR follows the 248-gap collar across its neighboring cuts

The [actual mixed collar](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) is at depth 172 near prime rank k=10,655,463. Its two parent cap-four verdicts do not suffice to classify their child. But **one fixed two-site XOR** does suffice *given those verdicts*, and it survives sliding the cut one site. No one fixed coordinate or one contiguous count on the original depth-172 row provides the same conditional answer.

Work with the width-19 window starting at ending rank k+j in that row. Its two width-18 apexes are L,R, and its width-19 apex is |L−R|. Sites of height 0 or 4 may independently toggle; every other marked magnitude is exact. Only the untoggled tape is an actual prime row. Let a,b,c denote physical toggles at offsets 44,48,50 from k, independent of the window's start. The decisive read is a XOR c.

For starts j=38,39,42,43 one parent is constantly 2. The high parent is on the right for j=38,42, and on the left for j=39,43. Its values at masks a+2b+4c=0,...,7 are
```
10, 6, 2, 2, 6, 2, 6, 2
```
independently of all other toggles. Conditional on that parent violating cap four, the possible masks are 0,1,4,6. The first has a XOR c=0 and the other three have a XOR c=1. Thus one XOR distinguishes 10 from 6 precisely when needed. The one-site slide from j=42 to j=43 swaps the high parent without changing the physical read. From j=43 to j=44 both parents become constant (2,0), so retire the read rather than carrying it indefinitely. The same marked read already works four sites earlier.

**Why the coordinate or count cannot replace it.** The differently labeled pairs with masks 0 versus 1, and 0 versus 4, have the same parent cap verdicts. Any single-coordinate test misses at least one comparison. An unweighted contiguous count has to include sites 44 and 50 to catch both. Then it includes site 46, an inactive toggle whose actual height is zero, the same starting height as site 44. Flipping 44 alone or 46 alone gives equal counts and identical parent verdicts but children 4 and 8 respectively. This also works for normalized toggle counts; with independently signed unit coefficients on a contiguous interval, choose the inactive site's two possible bits so its signed change cancels the active site's change. This lower bound is for ordinary counts, not an arbitrary weighted encoded sum. In particular it does not rule out taking the XOR of the two marked nonadjacent sites. The XOR is conditional on already known parent verdicts, not a single-query certificate for the unconditional child's verdict.

## Exact replay

```js
const P=191913031,R=15000,m=Math.ceil(Math.sqrt(P+R)),S=new Uint8Array(m+1),ps=[];
for(let i=2;i<=m;i++)if(!S[i]){ps.push(i);for(let j=i*i;j<=m;j+=i)S[j]=1;}
const primes=[];for(let n=P-R;n<=P+R;n+=2)if(ps.every(p=>n%p!==0))primes.push(n);
const at=primes.indexOf(P);if(at<180||primes.length-at<91)throw Error("prime interval");
let a=primes.slice(at-180,at+91);
for(let d=0;d<172;d++)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const ap=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0];};
const tab=[10,6,2,2,6,2,6,2];
for(const j of [38,39,42,43,44]){
 const X=a.slice(j+8,j+8+19), U=X.flatMap((v,i)=>v===0||v===4?[i]:[]);
 for(let mask=0;mask<1<<U.length;mask++){
   const x=X.slice();for(let k=0;k<U.length;k++)if(mask>>k&1)x[U[k]]=4-x[U[k]];
   const L=ap(x.slice(0,18)),R=ap(x.slice(1));
   if(j===44){if(L!==2||R!==0)throw Error(j);continue;}
   let t=0;[44,48,50].forEach((h,i)=>{if(x[h-j]!==X[h-j])t|=1<<i;});
   const left=j===39||j===43;
   if((left?L:R)!==tab[t]||(left?R:L)!==2)throw Error([j,mask]);
   const e=(t^(t>>2))&1;
   if(+(Math.abs(L-R)>4)!==+(Math.max(L,R)>4&&e===0))throw Error("shared read");
 }
}
```
This tests a finite actual starting collar and synthetic uncertainty within its marks. It does not prove a bound on the prime wall, or a universal small continuation state.

## The shared bit also travels as a single-cell read

[Hardy's depth-179 read](https://github.com/eliottcassidy2000/math/blob/677fd31d23234e0c5c9b7b8ce551c2cc37a264b9/research/gilbreath-248-gap-early-named-bit-and-interval-obstruction.md) is at the **fixed physical ending offset 50**. It is inside all four nonconstant width-19 windows above. Do not slide that coordinate when sliding the cut. We enumerated every common cell whose depth-172 dependency interval is wholly in [43,56], the intersection of all four input windows. Across the 1,024 shared completions conditioned on the high parent exceeding four, the following are the only separating bit positions (number bit positions starting at zero):

| Depth | Ending offset from k | Separating bit positions | Value of bit 2 if high parent is 10 |
|---:|---:|---|---:|
| 179 | 50 | 2 | 1 |
| 180 | 51 | 2 | 1 |
| 181 | 52 | 2 | 1 |
| 182 | 53 | 2, 3, 4 | 0 |
| 183 | 54 | 2, 3, 4 | 0 |
| 184 | 55 | 2, 3, 4 | 0 |
| 185 | 56 | 2 | 1 |

Thus there is one marked diagonal of sufficient cells, with a polarity change at depth 182 and again at 185. The depth-179 mark is the unique earliest single bit available inside the common input region. This is distinct from translating that bit to an adjacent ending offset or claiming that the bit is determined by the same physical transport everywhere outside these four windows.

For replay, extract offsets 38 through 61 at depth 172, enumerate its independent 0/4 toggles, and retain masks 0,1,4,6 on the three decisive sites. For each depth d=0,...,13 after 172, inspect each ending offset j=43+d,...,56. Compute for each bit the set of values in mask 0 and the set in masks 1,4,6; it separates iff the two sets are disjoint. Actual magnitudes in all these folds are ≤24 so bits 0,...,4 suffice.

## One wrong reply, without repeating a raw XOR

On the nontrivial parent-verdict branch, the four active inputs are 000, 100, 001 and 011, in coordinate order (a,b,c). Only 000 breaches. With repetitions, three copies of a XOR c suffice. With distinct linear query supports along each branch, exactly **four** raw XORs are necessary and sufficient: take a+c, a+b+c, a+b, c (over F2). The three nonzero competitors have answer words 1110,1101,1011 respectively, all at distance three from 0000.

To exclude a three-query adaptive tree, pad any short paths with extra fresh queries. For each input the at-most-one-error transcript set then contains four of the eight binary transcripts. The target's set and any competitor's must be complementary. At the first node each input has three transcripts with the truthful first answer and one with its opposite. Thus the first query must distinguish the target from every competitor. At the second node reached after the target's truthful first answer, the competitor has already spent its lie and its unique transcript there must use the opposite second answer from the target (the target occupies both leaves following its truthful second answer). Therefore this second query must *also* distinguish the target from every competitor. Over the three active bits the only such linear form is a+c, since it takes value one on the three independent differences. All irrelevant toggles have coefficient zero for this purpose because they vary independently even in each competitor class. The same support would have to be reused, proving the lower bound. This fault price is conditional on reliable parent verdicts, not the unconditional collar query problem.
