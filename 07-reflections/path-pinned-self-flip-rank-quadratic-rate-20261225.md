# Path-pinned self-flips: rank compression and quadratic exponential rate

Extends [Rotation 270 exact pinned self-line solver](https://github.com/eliottcassidy2000/each-problem/commit/8409ba4512fe21b9cd505491c33f7d75dbdcab4e) and the archived [Mode-B line tower](https://github.com/eliottcassidy2000/math/commit/de4a51ac94084b91e93b854a06f379dd9e498e1e). Use uniform literal descending-path tilings, not uniform unlabelled tournaments. There are M=binom(n,2)-(n-1) free tiles.

**Theorem.** The probability P_n of a tile being isomorphic to its backbone-preserving tile complement is O(n^4 2^(-n²/4)) as n→infinity. For even n>=4, it is at least 2^(1-n²/4). Hence for even orders log₂ P_n=-n²/4+O(log n). The lower bound is one explicit witness permutation and does not assume different permutations yield disjoint events. Odd-order sharp asymptotics remain open.

## Compression by non-involution support

For a witness permutation pi, let B be the b sites in vertex cycles of length at least three, S the other s=n-b sites. A fixed unordered pair with two individually fixed vertices requires a path pin (otherwise the complement sign contradicts itself). Thus at most two vertices are individually fixed (and if two they are consecutive).

The pair recurrence from Rotation 270 is x_{pi(e)}=x_e+s_e+c_{pi(e)} mod2, where c marks nonpath edges and s marks the reversal of sorted order. For every pair inside S, its pair orbit has length one or two. A fixed pair from a transposition must be nonpath, while for a length-two orbit the sum of the two sorting signs is zero, forcing equal c values. Therefore pi preserves adjacency in the induced backbone graph on S, and, by the actual pins, preserves its direction. That induced graph is a disjoint union of at most b+1 consecutive runs. pi is determined on S by a permutation of those runs of equal length; the increasing order within each run is forced. On B allow at most b! possibilities. Hence
```
# possible witnesses with defect b <= binom(n,b)(b+1)! b! <= n^(3b+1)
```
(with the evident harmless replacement by n! if b+1>n). For fixed b this is polynomial, not the unrestricted involution matching count. If b=0 the entire directed backbone must be preserved, forcing identity, which cannot flip any tile for n>=3. Values b=1,2 are impossible by definition. This gives the requested smaller marked rank register: exceptional sites plus a run permutation plus internal exceptional permutation.

## Bound their affine solution dimensions

Let F be the number of unpinned pair-orbits of a consistent witness; its tiling event has probability 2^(F-M). At most two S sites are individually fixed; among pairs inside S at most s/2 are fixed as unordered pairs (transposition pairs and possibly one fixed-vertex pair). Thus their total orbit count is at most binom(s,2)/2+s/4. For pairs between B and S, all orbit lengths are >=4 except those touching an individually fixed S vertex, whose lengths are >=3. Consequently orbit count <=sb/4+b/6. Within B, unordered pair orbits have length >=3 except antipodal pairs of vertex 4-cycles (at most b/2 actual pairs), so <=binom(b,2)/3+b/12. At least (s-b-1)/2 of the pair-orbits are pinned by backbone edges lying wholly inside S (each S-run contributes its length minus one, and each orbit contains at most two of those edges). Subtracting these pinned orbits yields
```
F-M <= -n²/4 + n + b - 1/2 - bn/4 + b²/6 + b/12.
```
This bound tolerates impossible witnesses and also a negative pinned-orbit lower bound, which only weakens it.

For b=3 all B vertices lie in a 3-cycle, so the cross orbit count improves to sb/6+b/3; this saves sb/12-b/6 and gives F-M<=-n²/4+O(1), just as the displayed b=4 bound. Each of these two fixed b contributions is at most O(n^b 2^(-n²/4)).

For 5<=b<=n/4, use b²/6<=bn/24. Multiplying by n^(3b+1) still makes the total for these b negligible relative to 2^(-n²/4): for sufficiently large n the logarithmic factor and O(b) terms together are <=bn/240 plus log₂ n. The remaining exponent correction is n-49bn/240, strictly negative linear in n already at b=5, then geometric in b. For b>=n/4, bn/4-b²/6>=bn/12>=n²/48, and the factor n! is only 2^O(n log n). Union bound over all b proves the theorem's upper bound. No assumptions about independence or typical witness multiplicity were needed.

## Even-order witness of matching exponential scale

Set n=2m and let pi cycle the four sites (0,m-1,2m-1,m) in that order. For each 1<=i<=m-2 swap i with m+i. Thus B consists of the four endpoints of two half-paths, S consists of two runs of length r=m-2 swapped in order.

Inspect the pair-orbits:
* Inside S: same-run orbits correspond to binom(r,2) pairs, of which r-1 are pinned; across the two runs there are r fixed swapped pairs and binom(r,2) other orbits, all unpinned. These recurrences are consistent. For r>=1 total free =r(r-1)+1.
* Between B and S: each paired S site gives two length-four orbits. The four boundary path pins lie in two separate orbits (including when r=1), with two consistent pins in each. Free count 2r-2. For example the orbit from {0,1} runs through {m-1,m+1},{1,2m-1},{m,m+1} and back, the only two pinned edges being the first and last, with cumulative sign zero between them. The right-hand endpoint orbit is the reflected counterpart. Other cross orbits have four complementary increments of total parity zero, and no pins.
* Inside B: the length-four edge orbit is unpinned; the diagonal orbit has the central path edge and one other edge. Its sorting parity and tile parity both odd, so consistent. Free count one.

Thus F=r²+r=(m-1)(m-2) for every m>=3. For m=2 check the four-site permutation directly: F=0. The event has probability 2^(F-M)=2^(1-n²/4) exactly. Independent orbit check verified every even n from 4 through 60, without enumerating tiles.

```js
function freeCount(P){let n=P.length,V=[],id=Array.from({length:n},()=>Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id[i][j]=id[j][i]=V.length;V.push([i,j])}
let seen=new Uint8Array(V.length),free=0;
for(let a=0;a<V.length;a++)if(!seen[a]){let e=a,par=0,pin=-1;do{
seen[e]=1;let [i,j]=V[e];if(j===i+1){let v=1^par;if(pin!==-1&&v!==pin)return -1;pin=v}let u=P[i],v=P[j];par^=Number(u>v)^Number(Math.abs(u-v)!==1);e=id[u][v];}while(e!==a);if(par)return -1;if(pin===-1)free++}return free
}

for(let n=4;n<=60;n+=2){
 let m=n/2,p=Array(n);
 p[0]=m-1;p[m-1]=n-1;p[n-1]=m;p[m]=0;
 for(let i=1;i<=m-2;i++){p[i]=m+i;p[m+i]=i}
 if(freeCount(p)!==(m-1)*(m-2))throw Error(n)
}
```

## Archive dictionary

[Tiling perfect matching](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) separates literal line pairs from class collapses. [Twisted involution coherence](https://github.com/eliottcassidy2000/math/commit/c5124696900d9e107047bbcf3b11187e56c60cda) highlights why an involution fails after path pins; almost all witnesses at the dominant exponential scale must instead have bounded defect. [Two-graph Burnside asymptotic](https://github.com/eliottcassidy2000/each-problem/commit/5b7326dd8de59c6169c143e75d4748ca250e1eab) counts fixed sectors, whereas our lower bound requires only one physical successful chart. The next sharper step is to classify b=3,4 admissible permutations exactly, resolve their overlaps, and do the next defect shell for odd n. No A000568 asymptotic or uniform-class theorem follows.
