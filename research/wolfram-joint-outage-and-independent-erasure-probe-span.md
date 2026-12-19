# A joint outage plus one erasure costs an extra cell

Use the [one-update probe model](https://github.com/eliottcassidy2000/math/blob/d363fc0717ad7d6661351edf1d22aedc6374d1b4/research/wolfram-shortest-noisy-one-update-rule-probes.md). Here an adversary erases all reports in a single interval of b consecutive sites and then may erase one more site anywhere. Let m≥2 be the neighborhood length and L=2^m−1. For b=L+1 the exact minimum occupied span is

    3L + 3 − m.

For elementary rules this means **21 occupied-span cells for an eight-site outage plus one separate erasure**. Counting possible label sequences without requiring them to come from overlapping neighborhoods suggests span 20, but that tempting count violates the de Bruijn boundary condition.

## Lower bound and the missing unit

Each nonzero neighborhood word must occur at least three times, since the outage could erase an occurrence and a separate erasure could erase another. A word with exactly three occurrences must have successive occurrence gaps at least L+1: otherwise a burst can erase two and the separate erasure can erase the last.

Suppose the n+m−1 windows intersecting the occupied span number at most 3L+1. If there are no words with more than three occurrences, every first occurrence must lie at or before index (3L)−2(L+1)=L−2, which cannot accommodate all L words. So the only possible equality case uses exactly 3L+1 windows, with one word H appearing four times and each other word exactly three times. There are no zero-word windows in that span. The L−1 first occurrences of the other words must occupy exactly the positions 0 through L−2. Their last occurrences must occupy exactly 2(L+1) through 3L, since all those last occurrences must lie at or above 2(L+1). A last occurrence is at least its own first occurrence plus 2(L+1); equality of sums forces equality for each word. Its middle occurrence is then exactly L+1 after its first. The ordered sequence of neighborhood words is forced to be

    P H H P H H P,

with P a nonempty list of all L−1 other words, in the same order each time. Two consecutive copies of H require H to be a loop in the de Bruijn graph. Since H≠0^m, it must be the loop at 1^(m−1). But repeated P must start at that vertex after the two loops, whereas the first P must start at 0^(m−1), because the finite seed is padded by zeros. This is impossible for m≥2. Thus at least 3L+2 windows are necessary.

For attainment, take three identical Euler tours of the graph with the zero loop deleted, based at 0^(m−1), and pause for one zero-loop step between successive tours. Each nonzero neighborhood has three occurrences with successive spacings L+1. The all-zero neighborhood can be tested at suitably separated exterior sites.

## General repeated-tour formula

If the experiment needs d surviving samples of every nonzero word after the burst (for example d=2t+e+1 for t wrong and e further erased reports), restrict to copies of one fixed Euler tour, with zero pauses only at the seam. With d+j copies, j≥1, every block of j consecutive inter-tour gaps must have sum at least b; each gap is at least L. There are d such blocks, starting at gap indices 1 through d. Their maximum disjoint subfamily has ceil(d/j) blocks, and gap indices j,2j,...,ceil(d/j)j hit them all. Thus the exact occupied-span window count within this recipe is

    min_(j≥1) [(d+j)L + ceil(d/j) max(0,b−jL)].

Subtract m−1 to obtain the occupied span. For b<L only j=1 need be tried. Otherwise the minimum lies at floor(b/L) or ceil(b/L): below b/L the displayed cost is nonincreasing in j (first vary j holding ceil(d/j) fixed, then lower that ceiling); above b/L it is strictly increasing. Outside the sharp case above this formula is an upper bound for arbitrary seeds, not a claim of unrestricted optimality.

## Replay

Exhaustive checks of 524,544 shorter seeds at widths two and three and the two constructive upper witnesses:

```js
function actual(seed,n,m,b){
 const L=(1<<m)-1,count=new Int32Array(L+1),first=new Int32Array(L+1),last=new Int32Array(L+1),mid=new Int32Array(L+1);
 let w=0;
 for(let i=0;i<n+m-1;i++){
  w=((w<<1)|(i<n?((seed>>(n-1-i))&1):0))&L;
  if(w===0)continue;
  if(count[w]===0)first[w]=i;
  if(count[w]===1)mid[w]=i;
  count[w]++;last[w]=i;
 }
 for(let a=1;a<=L;a++){
  if(count[a]<3)return false;
  if(count[a]===3&&(mid[a]-first[a]<b||last[a]-mid[a]<b))return false;
 }
 const occ=Array.from({length:L+1},()=>[]);w=0;
 for(let i=0;i<n+m-1;i++){
  w=((w<<1)|(i<n?((seed>>(n-1-i))&1):0))&L;occ[w].push(i);
 }
 for(let a=1;a<=L;a++)for(let i=0;i+count[a]-2<occ[a].length;i++)
  if(occ[a][i+count[a]-2]-occ[a][i]<b)return false;
 return true;
}
let checked=0;
for(const [m,w] of [[2,"110"],[3,"1011100"]]){
 const L=(1<<m)-1,b=L+1,n0=3*L+2-m;
 for(let n=1;n<=n0;n++){
  if(n===1){if(actual(1,1,m,b))throw Error("span 1");checked++;continue;}
  for(let v=(1<<(n-1))+1;v<(1<<n);v+=2){if(actual(v,n,m,b))throw Error([m,n,v]);checked++;}
 }
 const seed=(w+"0"+w+"0"+w).slice(0,-(m-1));if(!actual(parseInt(seed,2),seed.length,m,b))throw Error(seed);
}
console.log(checked);
```
