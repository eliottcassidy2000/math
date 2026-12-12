# A marked Pfaffian prefix erases bounded memory from the conditional Smith rank

For an adjacent-square deletion mask on a labeled cycle of m projective slots, let h count deleted comparisons, j count deleted runs, and B count deleted runs of length 1 mod 3. The paired Smith rank is 2 floor((m−B)/2). We use the [marked Pfaffian prefix inverse](https://github.com/eliottcassidy2000/math/commit/2cdabbaf4e635ca957d790bb9f6a6fad293102a4), which recovers the number of paths and every path-length multiplicity up to K−2 from the prefix through degree K. This is the marked prefix, not just the even real spectral read.

**For any memory r≥1, conditional on the marked prefix through degree r+2, the Smith rank distribution is identical under every full-support periodic r-step binary source.** The bound is sharp as a statement about which memory depths this prefix can erase: there are (r+1)-step sources changing the conditional distribution with the very same prefix. We formulate this for circular words of length m≥r+2 with both symbols; it makes no short-memory assumption on actual Rule 30.

## Why long runs forget their length

Assign each length-(r+1) binary word a positive weight, and weight a circular mask by the product of its local window weights. A periodic r-step Markov table is a special case. Conversely one can normalize positive local weights using the [transfer operator's positive Perron eigenvector](https://pmc.ncbi.nlm.nih.gov/articles/PMC7114965/): if w is the edge weight from context u to v, replace it by w h(v)/(λh(u)). The factors h telescope on a circle and λ^(−m) is common to all words of length m, so there is no restriction from row normalization.

Clip every run length at r. Any mixed window is specified by its first transition and its offset in {1,…,r} from the first position. Its existence and word content depend only on the clipped run list, because a segment in a mixed window uses at most r consecutive symbols of one color. The constant windows of a color have total count Σ_(runs of that color)(L−r)_+, determined by the total length of that color and the clipped list. Therefore, holding short runs and their positions fixed, changing the actual lengths of the long runs with the same total for each color does not change the source weight.

The marked prefix determines m−h, the path count. Its paths of length 1 represent retained gaps not followed by a deleted run; its paths of lengths 2,…,r represent deleted run lengths 1,…,r−1. Thus it specifies h, j, and the full histogram of those short deleted runs. Mark a uniformly chosen deleted-run start. Holding the whole zero-run list and the short deleted-run placements fixed, the residual long deleted lengths are uniformly distributed among ordered compositions of the remaining length h₀ into j₀ parts ≥r. This law for their multiset depends only on h₀,j₀, both determined by the prefix, so it remains valid after forgetting the extra conditioning.

In particular if s is the least length ≥r congruent to 1 mod 3 and B₀ counts already known short resonances, the exact conditional generating function is
```
E[v^B | prefix] =
 v^B₀ [z^h₀](z^r/(1−z)+(v−1)z^s/(1−z³))^j₀
       / [z^h₀](z^r/(1−z))^j₀ .
```
When j₀=0 the short data already determine B. This is an exact conditional law even though the prefix itself can have different frequencies under different sources.

## Sharp obstruction at the next memory depth

Use two zero runs of length 1 and two deleted runs. Compare lengths (r,r+2) with (r+1,r+1), so m=2r+4. The marked prefixes through r+2 agree because their two paths are all longer than r, the last visible length. At fixed prefix the two forms are the only possible unordered residual compositions. Their resonant counts differ: they are respectively (0,2), (1,0), or (1,0) according as r is 0,1,2 mod 3, and the ranks differ since m is even.

Now give the local word 0 followed by exactly r ones followed by 0 an extra weight γ≠1, and all other length-(r+2) windows weight 1. This changes the relative mass between those two compositions by γ. Therefore an (r+1)-step periodic Markov source can change the conditional rank under that same prefix. This does not require a zero transition or an aperiodic mask hypothesis.

## At memory three the first necklace interaction has just two states

For four-letter window weights w and opposite symbols x,y, a run of color x and length L contributes the unary factor
```
w_xxxx^((L−3)_+) · (w_yxxx w_xxxy)^[L≥3] · w_yxxy^[L=2].
```
Across an x-to-y boundary, set s=1 if the x run is a singleton and t=1 if the y run is a singleton. The pair weights for (s,t)=(0,0),(1,0),(0,1),(1,1) are respectively
```
w_xxyy,     w_yxyy,     w_xxyx,     w_yxyx.
```
This lists each mixed window exactly once: the 1-boundary 3+1 windows go to the length-≥3 unary factors; the 2-boundary 1+2+1 windows go to the length-two unary; the 2+2, 1+1+2, 2+1+1 and alternating cases are the listed pair weights. After absorbing row and column scales into the unary weights, the only interaction is κ_xy^(st), where κ_xy=w_xxyy w_yxyx/(w_yxyy w_xxyx). Thus a four-letter local source can read whether singletons of opposite colors touch, an oriented necklace statistic discarded by the run histogram. Order matters even though all remaining long lengths wash out after the marked prefix.

For an explicit exact generating machine, let L_(x,s) be the unary run generating series for color x and singleton flag s, with a length variable for that color and a factor v for each resonant deleted run. Include the absorbed singleton scales in these series. The trace of the j-th power of the following 2×2 matrix counts the rooted run lists:
```
M_(s,t)=Σ_(b=0,1) L_(1,s) L_(0,b) κ_10^(sb) κ_01^(bt).
```
Extract the coefficients of the two length totals and normalize by v=1; the label/start factor cancels. The [two-step law](littlewood_carousel_second_order_markov_mask_rank_20261212.md) is the special case with no genuine cross interaction.

## Replay
```js
function word(L,Z){return L.map((n,i)=>"1".repeat(n)+"0".repeat(Z[i])).join("");}
function circ(s,k){const p=s+s.slice(0,k-1),a=Array(1<<k).fill(0);for(let i=0;i<s.length;i++)a[parseInt(p.slice(i,i+k),2)]++;return a;}
const W=s=>BigInt(parseInt(s,2)+2);
function verify4(s,L,Z){
 let byWindow=1n,byRun=1n;
 circ(s,4).forEach((v,i)=>{byWindow*=BigInt(i+2)**BigInt(v);});
 function unary(x,l){
  const y=x==="1"?"0":"1";
  return W(x.repeat(4))**BigInt(Math.max(0,l-3))*
    (l>=3?W(y+x+x+x)*W(x+x+x+y):1n)*(l===2?W(y+x+x+y):1n);
 }
 function pair(x,y,l,r){
  return W(l>=2?(r>=2?x+x+y+y:x+x+y+x):(r>=2?y+x+y+y:y+x+y+x));
 }
 for(let i=0;i<L.length;i++){
  byRun*=unary("1",L[i])*unary("0",Z[i])*pair("1","0",L[i],Z[i])*
    pair("0","1",Z[i],L[(i+1)%L.length]);
 }
 if(byRun!==byWindow)throw Error("four-word factors");
}
let f=0;
for(let m=4;m<=14;m++)for(let b=1;b<(1<<m)-1;b++){
 let s=b.toString(2).padStart(m,"0");
 while(s[0]!=="1"||s.at(-1)!=="0")s=s.slice(1)+s[0];
 const L=s.match(/1+/g).map(w=>w.length),Z=s.match(/0+/g).map(w=>w.length);
 verify4(s,L,Z);f++;
}
let swaps=0;
for(let r=1;r<=8;r++)for(let a=0;a<=5;a++)for(let b=1;b<=6;b++)
 for(let c=1;c<=5;c++)for(let d=1;d<=5;d++){
  const w=word([r+a,c,r+b],[r,d,2]),v=word([r+a+1,c,r+b-1],[r,d,2]);
  if(String(circ(w,r+1))!==String(circ(v,r+1)))throw Error("clip");swaps++;
 }
for(let r=1;r<=8;r++){
 const a=word([r,r+2],[1,1]),b=word([r+1,r+1],[1,1]);
 if(String(circ(a,r+1))!==String(circ(b,r+1)))throw Error("sharp tie");
 if(circ(a,r+2)[(1<<(r+1))-2]===circ(b,r+2)[(1<<(r+1))-2])throw Error("new window");
}
console.log({fourWindowWords:f,longRunSwaps:swaps,sharpCases:8});
```
Checks 32,730 circular four-window factorizations, 7,200 clipping-preserving transfers, and the sharp pair for memory 1 through 8.
