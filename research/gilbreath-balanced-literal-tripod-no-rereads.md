# Balance the literal dyadic tripod and remove its reread

Take the two-row literal-stride tripod construction from [Heraclitus](https://github.com/eliottcassidy2000/math/blob/78585378e2a4c2469b5226670f8b0eb9c844b18b/research/gilbreath-literal-dyadic-tripod-cubic-panel-optimal-chain-repair_20261215.md), with low fiber size ell=2h, a power of two with h≥4. All queries here are literal nonwrapping differences by powers of two; the new stride-2 steps need not flip a single binary digit. The symmetric construction has maximum arm length exactly ceil((ell−1)/3) in every fiber, and every chain repair reaches its unrestricted minimum **without a reread**.

## Exactly balanced arms when h=3j+2

Take center j. Keep the top-right arm j→j+1→…→h−1. The left arm runs j→…→0→h→…→h+j−1, then jumps by 2 to h+j+1. The third runs j→h+j→h+j+2→…→2h−1. The two stride-2 moves give one bottom vertex to the short arm and take it away from the long arm. Each arm now has 2j+1 edges, and the three cover the vertex set meeting only at j. For h=3j+1 keep the old arms with lengths 2j,2j,2j+1, already balanced as far as possible. The ports of the second and third arms can compare at stride h, and the first arm's port compares to h+j in the third arm at stride 1 (both residue cases). Those are fresh cross-arm comparisons inside the fiber. Each core edge still changes only a high bit and connects equal ports in its two fibers.

## Replace the old central-link read

A failing class consists of two arms of a edges with their joining link in the middle, giving 2a+1 possible fault edges. Omit the matched depth read that would repeat the joining link. The a−1 remaining fresh matched-depth comparisons, normalized by their initial path sums, locate the unsigned distance except that they group the link with the two first arm edges. Read the port-to-other-arm comparison in **both** fibers, also normalized by each old path. This gives two side flags: left, right, or neither. They distinguish the central triple and every other left–right pair. There are precisely a−1+2=a+1 reads, matching the unrestricted cyclic interval bound; the initial and repair edges are all distinct. In particular this works on a two-fiber theta, with no third fiber available.

## Exact balanced-theta instances

For a two-fiber panel N=2ell with even log₂ ell, ell≡1 mod 3. The three arms now have exactly (ell−1)/3 edges. Each of the three theta chains has (N+1)/3 edges. Thus for every N=2^(2m+1), m≥2, the literal dyadic first panel with N+1 reads and its no-reread final batch attain the [unrestricted N+1-read connected bridgeless benchmark](https://github.com/eliottcassidy2000/math/blob/015928cabe1cf7fa4efcdea79cd44cea2250d588/research/gilbreath-two-audit-unrestricted-balanced-theta-optimum.md): total N+1+ceil((N+1)/6). This is a first-panel-size result, not a claim of optimum over all first-panel sizes. The prism construction gets the same improvement in worst-arm length on each affected scale; at N=512 it achieves the previously known 532 total, now with only distinct reads.

Archive draws: [tournament seam upgrades](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-mod-four-seams-optimal-exact-upgrades.md), [Zeckendorf named height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-shear-return-quotient-and-metric-height.md), [Pollock and Moore cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/modular-sixty-pollock-unit-cutoffs-and-moore-parity.md). Geometric gluing retains the named side as a separate mark, and replacement costs are proved on literal cells rather than on projected signatures. This reconstructs a parity tape, not a bound on the actual height of the prime-gap wall.

```js
for(let h=4;h<=4096;h*=2) {
 const j=Math.floor(h/3),seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i);
 const A=[...seq(0,j).reverse(),...seq(h,h+j-1),...(h%3===2?[h+j+1]:[])];
 const B=seq(j,h-1);
 const C=[j,h+j,...seq(h+j+(h%3===2?2:1),2*h-1)];
 const T=[A,B,C], ports=T.map(a=>a.at(-1));
 const pow=n=>n>0&&!(n&(n-1));
 if(new Set(T.flat()).size!==2*h || T.flat().length!==2*h+2 ||
 T.some(a=>a.slice(1).some((v,i)=>!pow(Math.abs(v-a[i])))) ||
 !pow(ports[0]-(h+j))&& !pow(h+j-ports[0]) || !pow(ports[2]-ports[1]) ||
 Math.max(...T.map(a=>a.length-1))!==Math.ceil((2*h-1)/3))throw Error(h);
 for(const row of T) {
  const a=row.length-1, seen=new Set;
  for(let t=0;t<=2*a;t++)seen.add(Array.from({length:a-1},(_,i)=>+(Math.abs(t-a)<=i+1)).join('')+'|'+ +(t<a)+'|'+ +(t>a));
  if(seen.size!==2*a+1)throw Error([h,a]);
 }
}
```
