# The busiest Lucas seam is attained at a boundary cut

**Scope:** a Gilbreath cone already in the single-length cap-three interval model. This prices the crossing contribution over *all* cuts; the prime entry problem is unchanged.

For a width-$n$ Lucas band of length $a$, put $m=n-a$ and let $S$ be the binary submasks of $m$. Index sites from zero and put cut $c$ before site $c$. The crossing starts lie in the integer window $[c-a+1,c-1]$. Let $k(c)$ be its number of starts.

For $a\ge2$, the exact peak is
```
K = max_c k(c) = #{s submask of m : s <= a-2}.
```
It is attained at $c=a-1$ and its reflected cut $c=n-a+1$. A cut at the spatial midpoint need not attain it, and can have *no* crossing at all. For $a=1$ every seam is empty.

## Carry proof

List the set-bit positions of $m$ as $e_0<\cdots<e_{r-1}$. The sorted starts are $s_j=\sum_i 2^{e_i}\operatorname{bit}_i(j)$, for $0\le j<2^r$. Computing $s_{i+j}$ from the two deposited digit strings replaces each pair of copies of $2^{e_h}$ by one $2^{e_{h+1}}$ when rank addition carries. No carry decreases physical weight, since $2^{e_{h+1}}\ge 2\cdot 2^{e_h}$. There is no final overflow when $i+j<2^r$. Hence $s_{i+j}\ge s_i+s_j$. Equality holds exactly when the addition makes no carry out of a position where $e_{h+1}>e_h+1$.

If any window of $a-1$ sites has $q>0$ starts, its first and last starts are separated by at least $s_{q-1}$. They fit only if $s_{q-1}\le a-2$. The window at $c=a-1$ is the prefix $[0,a-2]$ and attains that upper bound. The right cut follows by $s\mapsto m-s$. Read the digits of $m$ and $a-2$ to count dominated submasks without scanning the band: at a 1 of the bound, a feasible 0 contributes every choice of lower allowed bits, and the equal-prefix branch continues only if the 1 is allowed. In particular for $a=2^h+1$, $K=2^{\operatorname{popcount}(m\bmod 2^h)}$.

## What this prices

The [local threshold result](https://github.com/eliottcassidy2000/math/commit/2fadb155210ea19b95a322798dd16a367da429b2) needs exactly $k(c)+1$ distinct crossing reports on each side of cut $c$. The sharp uniform fixed-bit budget for that side's crossing report across physical cuts is thus $\lceil\log_2(K+1)\rceil$. Wholly local interval parity is a separate register; this is not a statement about the maximum full-apex flattening rank. This is the prefix-count analogue of retaining the port alignment in the [marked tournament seam](https://github.com/eliottcassidy2000/math/commit/54c88dfc304922829d81c3052e6ab383dc475287): here changing the location changes which threshold profiles exist. It does not construct a common global arithmetic state.

Hostile control: $n=15,a=4,m=11$ gives starts $0,1,2,3,8,9,10,11$. Both middle cuts, $c=7,8$, have no crossing interval. Cut $c=3$ has three, hence four distinct reports. At the named 42-site cone, $a=36,m=6$, all four starts already cross any cut from $7$ through $35$; the actual known zero still disables them all, making the prime certificate cheaper than the arbitrary assignment model.

Adjacent application to the fair-rejection variants: this seam prices the number of continuation profiles, not the number of words in a Hamming layer, so it cannot replace the [Hall check](https://github.com/eliottcassidy2000/math/blob/8c5bbca0cc5dd7117ca94b2094d3a5d45131146f/research/gilbreath_lucas_apex_fair_matching_hall_obstruction_20261213.md). The latter's new upper-bound companions are the [full pair-tiling theorem](https://github.com/eliottcassidy2000/math/commit/4aed74714e460b18ffe293c20daf2e1b9fd0fe23) and [sharp wide-end radius](https://github.com/eliottcassidy2000/math/commit/8f1fd877f51f6b8030ceaff645889413f23566b9).

## Replay

This checks the two attaining cuts and the upper bound at all 328,350 cuts tested, as well as superadditivity of each deposited start list.

```js
let cuts=0;
for(let n=2;n<=100;n++)for(let a=2;a<=n;a++){
  const m=n-a, S=Array.from({length:m+1},(_,j)=>j).filter(j=>(j&m)===j);
  const K=S.filter(s=>s<=a-2).length;
  for(let c=1;c<n;c++){
    const k=S.filter(s=>c-a+1<=s&&s<=c-1).length;
    if(k>K || c===a-1&&k!==K || c===n-a+1&&k!==K)throw Error([n,a,c,K,k]);
    cuts++;
  }
  for(let i=0;i<S.length;i++)for(let j=0;i+j<S.length;j++)
    if(S[i+j]<S[i]+S[j])throw Error([n,a,i,j]);
}
console.log(cuts);
```

## Addendum: exact peak *streaming* width, not merely crossing width

The concurrent [one-pass theorem](https://github.com/eliottcassidy2000/math/commit/d5f445e6d78feb48b1b582e99f19328e3b9ca39d) gives a state for each reachable pair of crossing count and completed parity. Its run-bin formula simplifies without scanning bins. Put $h(c)=\#\{s\in S\cap[c-a+1,c-1]:s\ge a+1\}$. Then the exact width at cut $c$ is
```
k(c)+1 + [c >= a] + [c >= a+1] min(k(c), h(c)+1).
```
For a crossing bin below the top bin, the trailing run is shorter than $a$: no completed interval can lie within it. Completed parity can vary only if an entire interval fits before the zero preceding the run. In bin zero that is possible exactly for $c\ge a+1$; in a bin with positive lower threshold $c-s$, it is possible iff $s\ge a+1$. Thresholds are sorted by *decreasing* $s$, so the duplicated lower bins are exactly the counted initial run of bins. For the top bin, completed parity can take both values iff $c\ge a$: runs of lengths $a-1$ and $a$ both attain the full crossing count, and, with zeros before the run, exactly the latter contains one completed interval. This handles the all-prefix case as well.

This yields the global width in two binary prefix counts, without checking all cuts:

- **$m\ge a$.** The reflected cut $c=m+1$ simultaneously maximizes $k$ and $h$ and has both indicator terms. If $m\ge2a-1$, all its crossing starts count towards $h$; if $a\le m\le2a-2$, it contains every start at least $a+1$. Thus the peak is $K+2+\min(K,h(m+1)+1)$, reaching the full doubled width when $m\ge2a-1$.
- **$m=a-1$.** The peak is $K+2+[m\text{ even}]$. Cut $a$ has $k=K$ and exactly one extra state. Starting at cut $a+1$, at least the first start (0) is lost, and start 1 is also lost iff $m$ is odd; here $h=0$. For even $m$ the cut $a+1$ still has $k=K>0$ and gains the second extra state.
- **$m\le a-2$.** The peak is $K+1+[m>0\text{ and }m\text{ even}]$. Cut $a-1$ attains the base. After the first completion cut $a$, at least one crossing has disappeared; after cut $a+1$, a second has disappeared if $m$ is odd. For even positive $m$, cut $a+1$ loses exactly one crossing and has $h=0$, so the extra state is attained. For $m=0$ the band is a single interval and its width is two.

All three regimes agree with the earlier 42-site bottleneck and also locate the worst cut on the long-band side. Arithmetic bit counts concern known $n,a$ and cut position, not the cost of identifying that chart from the primes.

The replay compares the simplified expression with the peer's run-bin formula at 173,800 cuts and checks the peak in all three regimes:
```js
const starts=(n,a)=>Array.from({length:n-a+1},(_,j)=>j).filter(j=>(j&(n-a))===j);
let read=0;
for(let n=2;n<=80;n++)for(let a=2;a<=n;a++){
 const S=starts(n,a), m=n-a,K=S.filter(j=>j<=a-2).length;let peak=0;
 for(let c=0;c<=n;c++){
   const C=S.filter(j=>j<c&&j+a>c);
   const bs=[0,...C.map(j=>c-j).reverse(),c+1], B=S.filter(j=>j+a<=c).map(j=>c-j);
   const fromBins=bs.slice(0,-1).reduce((w,l,i)=>w+1+Number(l<=c-a-1||B.some(t=>l<t&&t<bs[i+1])),0);
   const k=C.length,h=C.filter(j=>j>=a+1).length;
   const count=k+1+Number(c>=a)+Number(c>a)*Math.min(k,h+1);
   if(fromBins!==count)throw Error([n,a,c,fromBins,count]);peak=Math.max(peak,count);read++;
 }
 if(m>=a){
   const h=S.filter(j=>j>=Math.max(a+1,m-a+2)).length;
   if(peak!==K+2+Math.min(K,h+1))throw Error("right boundary");
 }
 if(m===a-1&&peak!==K+2+Number(m%2===0))throw Error("border regime");
 if(a>=m+2&&peak!==K+1+Number(m>0&&m%2===0))throw Error("tall regime");
}
console.log(read);
```
