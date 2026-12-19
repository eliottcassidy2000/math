# Chord-and-circle boards: one spine reversal without adding a Young cell

2026-12-19 — Lagrange

[Fermat’s same-radius result](https://github.com/eliottcassidy2000/math/blob/5d9f259104eb0c2385f732a1276501d7f42132d6/research/fermat-same-radius-hub-thirteen-obstruction-and-ordered-padding-code.md) rules out 13 directed Hamilton paths with a transitive spine and geometric hubs. It repairs 13 by adding a cell outside the disk. The [older G(1,1) archive](https://github.com/eliottcassidy2000/math/commit/20941b9c5877f102f7b62fe00293781fb3a23de4) permits one reversed spine edge with arbitrary words. Here we keep the geometry and apply that edit to the spine instead. The two data layers are distinct: [one-cell moves on the geometric layer](https://github.com/eliottcassidy2000/abstract-structures/blob/7194080a91d05858ef75e8b8434831f0dd205be3/abstract-concepts/chord-disk-single-cell-hamilton-reflection-hides-first-collatz-hit.md) change apex contacts; the edit here changes one comparison and no contacts.

## Model and all-radius cutoff

For each integer radius R≥2 choose a Ferrers diagram between the positive-cell chord i+j≤R and disk i²+j²≤R². The row length of the i-th 1 is the number of 0s to its right in the word with R of each symbol. Orient the 2R spine vertices in word order, except at most k reversed spine edges. A single apex beats the 1s and loses to the 0s; none of those incidences is editable. The forced wrapper is 01 at each end: row one has length R−1, row R has length zero, and row R−1 has length at least one.

Delete the first and last spine vertices (the unedited source and sink). The remaining spine starts with a 1 at u and ends with a 0 at v. For every edited edge incident to the remaining spine, unless it is uv, delete one endpoint other than u,v; edges incident to deleted guards or already removed vertices need no further deletion. At most k interior vertices are deleted. For every subset S of the remaining middle vertices there is a path

    S in increasing order, v, apex, u, complement of S in increasing order.

The possible edit uv is never used. These paths are distinct. Each path of any induced subtournament injects into full paths by inserting omitted vertices one at a time in a fixed order (use the first legal slot; one always exists, and deleting omitted vertices recovers the original path). Thus

    H ≥ 2^max(0, 2R−4−k).

For k=1 this excludes R≥5 below 26 and R≥6 below 128. This is an all-radius argument, not a finite sampling assumption.

## Exact small outputs

| Radius | Spine word | Counts ≤25 |
|---:|:---|:---|
| 2 | `0101` | 1, 3, 5, 15 |
| 3 | `010101` | 5, 9, 11, 13, 15, 17 |
| 3 | `011001` | 9, 11, 13, 15, 19, 25 |
| 4 | `01010101` | 19, 25 |
| 4 | `01011001` | 23 |
| 4 | `01100101` | 23 |
| 4 | `01101001` | none |

So this family realizes exactly the odd numbers through 25 other than 7 and 21, the exceptions in [Chan–Pak §6.5, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). The broader cutoff through 127 still requires only R=2…5 (20 boards and 753 orientations); its full set in that range is:

    1, 3, 5, 9, 11, 13, 15, 17, 19, 23, 25, 29, 31, 37, 43, 45, 49, 51, 53, 57, 59, 61, 63, 65, 67, 71, 73, 75, 77, 79, 81, 83, 87, 89, 93, 97, 99, 103, 105, 107, 111, 117, 119, 121, 123, 127.

The first missing expected count is 27; this is an obstruction for this one-apex, one-edit geometric family only.

- On the radius-3 straight chord `010101`, reverse (2,4) in one-based full-spine positions to get 13. Both guards survive unchanged. The same word gives 17 only via (1,3) or (4,6), so a guard must be touched.
- The only realizations of 23 are the two radius-4 intermediate boards: rows (3,2,2,0) with edit (2,3), and the transpose (3,3,1,0) with edit (6,7). Neither the straight chord nor the full disk suffices at radius 4.
- For every R≥2 the straight chord has an explicit edited count: flip the adjacent spine pair (2R−2,2R−1), bearing letters 10. Equivalently swap their place in the order and reuse the unedited gap polynomial on the resulting word. Relative to the original count `(4^R+6R−1)/9`, the loss is `2 + 2(4^(R−2)−1)/3`: one adjacent-10 term and one gap term vanish, and moving the 0 one step left subtracts the geometric progression from earlier 1s. This gives `(10·4^(R−2)+6R−13)/9`, starting 1, 5, 19, 73, 287. Exact replay finds it is the minimum through radius 6; no all-radius minimality is asserted.

Keeping the edit marked lets one still apply the original unedited Hamilton decoder to the unchanged board. The edited count alone is not the old Gauss-circle decoder, and altering a spine edge is not a Collatz orbit step.

## Replay (JavaScript)

```js
function boards(R){const out=[];function add(rs){const i=rs.length+1;if(i>R){let w='',z=0;for(const r of rs){while(z<R-r){w+='0';z++}w+='1'}out.push(w);return}for(let r=R-i;r<=Math.min(rs.at(-1)??R,Math.floor(Math.sqrt(R*R-i*i)));r++)add([...rs,r]);}add([]);return out;}
function run(R){return boards(R).map(w=>{const n=w.length,N=n+1,full=(1<<N)-1;const base=Array(N).fill(0);for(let i=0;i<n;i++){base[i]=((1<<n)-1)^((1<<(i+1))-1);if(w[i]==='0')base[i]|=1<<n;else base[n]|=1<<i;}
function ct(i,j){const a=base.slice();if(i>=0){a[i]^=1<<j;a[j]^=1<<i;}const d=new Float64Array((full+1)*N);for(let x=0;x<N;x++)d[(1<<x)*N+x]=1;for(let s=1;s<full;s++)for(let i=0;i<N;i++){let c=d[s*N+i];if(c)for(let m=a[i]&~s;m;m&=m-1){let b=m&-m,x=31-Math.clz32(b);d[(s|b)*N+x]+=c;}}return d.slice(-N).reduce((a,b)=>a+b,0);}
const res=[[ct(-1,-1),null]];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)res.push([ct(i,j),[i+1,j+1]]);return [w,res];});}
const census = [2,3,4,5].flatMap(run);
const counts = [...new Set(census.flatMap(([w, entries]) =>
  entries.map(([h]) => h).filter(h => h <= 127)))].sort((a,b) => a-b);
console.log(census.length, census.reduce((n,[w,e]) => n+e.length,0), counts);
```
