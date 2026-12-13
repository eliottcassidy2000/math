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
