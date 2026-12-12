# Moving spectators cuts the four-player dice isolator to six swaps

The corrected [Jeffries construction of Cinna Davis and GPT-6.2 Astra](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) uses adjacent face swaps that cancel on unwanted subsets. [Ramanujan](ramanujan_jeffries_hypertournament_top_arity_ten_swap_isolator_20261212.md) sharpened the local minima to four and ten swaps when every spectator outside the target game stays above the edited pair. Allow spectators to go below the marked pair as well. The exact top-arity minima become **two swaps for triples and six for quadruples**, with consecutive edited layers in both cases. The templates also pack into two or six interleaved balanced progressions in place of four or thirteen layer segments.

The cost counts swaps of the same pair, with at most one swap per layer, and all other score changes through the target arity required to vanish. This is not a lower bound for arbitrary dice edits or the overall number of faces.

## Local moment dictionary

Let i,j be the swapped adjacent pair. At distinct integer layer h_l, a swap transfers one signed copy ε_l of the product of the smaller-face counts of the remaining players in each game containing i,j. For any other player v its smaller-face count is x_v(l)=h_l+1_{v below pair}. Therefore the transfer in a game with extra players B is

    D(B) = Σ_l ε_l ∏_{v∈B} x_v(l).

Games omitting either i or j are unchanged. Write D(x,y)=Σ ε_l x(l)y(l). All spectator players may share one below/above pattern g.

For triples, use layers (0,1), signs (−,+), let the target extra player have smaller-face counts (0,1), and give every spectator counts (1,1). This transfers one win in the target only. The pair must have zero net transfer, so one swap never suffices.

For quadruples use the following six consecutive layers, with extra target players u,v. The coordinates are smaller-face counts, not indicators.

    layer  h       0   1   2   3   4   5
    sign  ε        −   +   +   −   −   +
    spectator g   1   2   2   4   4   5
    target u      1   1   3   4   4   5
    target v      0   1   2   4   5   6

The signed sums of 1,g,u,v vanish; D(g,g)=D(g,u)=D(g,v)=0 and D(u,v)=1. These are all relevant reads, including two distinct spectators because they use the same pattern. Each count is h or h+1, hence achievable by placing the matching player below or above the pair. Adding an arbitrary common integer shift to the layer indices preserves every moment above by the vanished lower moments.

## Why four swaps cannot give a unit transfer

The empty extra set forces the number of edits to be even. For two swaps, every target single-player read forces that count to be equal at the two layers. Their product read then vanishes. At four swaps, for each extra player the list of its four counts is nondecreasing in the layer order, since it is h or h+1. Ignore global sign and consider the three possible sign patterns with first sign positive.

* With ++−−, the sum of the first two counts is strictly below the sum of the last two: the first and third layers differ by at least two. This contradicts the target's single-player condition.
* With +−+−, the zero single-player read forces equality within both consecutive layer pairs, so the product read vanishes.
* With +−−+, write the two target lists as (a,a+p,a+p+q,a+2p+q) and (b,b+s,b+s+t,b+2s+t). The equal end gaps follow from the zero individual reads. All gaps are nonnegative integers, and the product read is 2ps+pt+qs. If p and s are both positive this is at least two. If p=0, both end pairs in the first list have equal counts. Their distinct layers must be consecutive, with the smaller layer using its +1 and the larger layer its +0. Hence the middle gap q is at least two (the middle layers differ by at least one and the upper one uses +1). The read is zero or at least two. The same reasoning applies when s=0.

This proof does not need any spectator, so six is necessary even with exactly four players. The six-row table attains it.

## Balanced packing without dilating the template

Use the balanced arithmetic progressions of Section 2 of the corrected proof. Let their length be D and let L=2 or 6 be the local template width. For each of the binom(r,2) slots indexing an unordered pair in an r-set, allocate an interval of LD consecutive layers. Split it into the L progressions of stride L, one per residue l. The polynomial address associated with an r-set S and a fixed tie-order index has the same local progression index x in each residue, so the actual edit layers are H+Lx+l: this translates, rather than dilates, the template.

In a given residue, use the ordinary field-value order if g(l)=h_l, and reverse that order if g(l)=h_l+1. The balance proof in the corrected manuscript is invariant under this reversal, since for each set the ordered field values have an exchangeable law and the tie-slot averages are unchanged. At S's polynomial address the fiber S is thus first or last as required, putting **all** spectators above or below the pair. Within that fiber assign slots to realize the target bits and swap sign. Addresses are distinct for distinct S; distinct unordered pairs use separate intervals, so edits do not collide. Each residue progression starts exactly balanced for all game sizes through r.

It follows that for r=3 or 4, any simultaneous assignments of weak rankings on the r-sets, with all smaller games exactly tied, can be realized with L binom(r,2) D common faces per die and consecutive integer labels. Sum one unit transfer for each strictly ordered pair in an r-set to obtain the same win-count order as the prescribed weak ranking. This is a top-arity compiler, not a new face-count exponent or a compiler for arbitrary mixtures of lower-arity rankings.

## Replay

The code enumerates all rolls before and after each switch, checking 738 games and 1,719,784 tuples, with multiple spectator counts and shifts.

```js
const data=[
 {r:3,sign:[-1,1],g:[1,0],v:[[0,0]]},
 {r:4,sign:[-1,1,1,-1,-1,1],g:[1,1,0,1,0,0],v:[[1,0,1,1,0,0],[0,0,0,1,1,1]]}
];
let games=0,tuples=0;
for(const {r,sign,g,v} of data)for(let n=r;n<=r+3;n++)for(let off=0;off<=2;off++){
 const F=off+sign.length+1,V=Array.from({length:n},(_,i)=>i),before=V.map(()=>[]),after=V.map(()=>[]);
 for(let t=0;t<F;t++){
  const l=t-off,active=l>=0&&l<sign.length, group=V.slice(2), mark=i=>i<r?v[i-2][l]:g[l];
  const S=active?[...group.filter(mark),...(sign[l]>0?[0,1]:[1,0]),...group.filter(i=>!mark(i))]:V.slice();
  const T=S.map(i=>active&&i<2?1-i:i);
  S.forEach((i,j)=>before[i].push(n*t+j));T.forEach((i,j)=>after[i].push(n*t+j));
 }
 for(let mask=1;mask<1<<n;mask++){
  const P=V.filter(i=>mask>>i&1);if(P.length<2||P.length>r)continue;
  const count=faces=>{
   const W=V.map(()=>0);
   function rec(i,w,h){if(i===P.length){W[w]++;tuples++;return;}
    const p=P[i];for(const f of faces[p])rec(i+1,f>h?p:w,Math.max(f,h));}
   rec(0,-1,-1);return W;
  };
  const a=count(before),b=count(after);
  if(!V.every(i=>b[i]-a[i]===(mask===(1<<r)-1?(i===0?1:i===1?-1:0):0)))throw Error([r,n,off,mask]);
  games++;
 }
}
console.log({games,tuples});
```
