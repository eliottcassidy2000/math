# Exact post-bridge first-drop densities on both twenty-odd Pell branches

On the [two marked twenty-odd cooling bridges](https://github.com/eliottcassidy2000/math/blob/8068e32d108927ec4c3eacbae5c8e2754135b77d/research/collatz-twenty-odd-double-square-both-cooling-branches-unbounded-drop.md), the post-bridge register is uniformly distributed at every available dyadic precision in the Pell exponent index, not just surjective. In each case the *unnormalized* post-bridge register gains an exact two digits over differences of marked indices. This transfers the [one forward cutoff for all late pre-drop joins](https://github.com/eliottcassidy2000/math/blob/f73f21f681e25de73c652ec7d3fdd236cfc42dc3/research/ramanujan-collatz-uniform-late-join-forward-cutoff.md) to each marked Pell bridge, with no independence assumption across different landings.

## Isometry in both bridge cylinders

Write the marked exponent as e₀+24576k, and write c(k) for the square-chord root (the Pell X-coordinate divided by 2^15). The cited norm-one calculation gives v₂(c(k)−c(l))=v₂(k−l). Consequently, the restriction c≡c₀ mod 2^(d+2), where d=v₂(c₀), picks one index class mod 2^(d+2). The 2-adic c₀ is any root of the virtual chord square on the specified branch.

Let L be the bridge length after h cooling halvings, and write w(k) for the landing after the bridge. There is an exact affine relation on this cylinder: w is an odd-unit multiple of c² divided by 2^(h+L−2), plus a fixed rational offset. This follows from u=(4c²+5)/(2^22+3^20), from y=(3^20u−1)/2^h, and from w=(3y+1)/2^L on the words 1000 and 10. For two distinct k,l in the same cylinder, c(k)+c(l) has valuation d+1, since both values are congruent to c₀ mod 2^(d+2). Hence
```
v₂(w(k)−w(l)) = v₂(k−l) + d+3−h−L = v₂(k−l)−2.
```
This holds for (h,L,d)=(2,4,1) and (3,2,0) alike. In the normalized index j=(k−k₀)/2^(d+2), the shifts are +1 and 0, respectively. The landing at the virtual center is −1, so the h=2 cylinder gives exactly the odd register (one forced odd shortcut); h=3 gives every residue. Precision is exact: over one index period 2^m in j, the h=2 landing runs once through all odd residues mod 2^(m+1); the h=3 landing runs once through all residues mod 2^m. This is conditional on the specified bridge cylinders, not a claim about all even chord roots.

## First-drop survivor counts

The pair (steps, odds) on leaving the bridge is (26,20) for h=2 and (25,20) for h=3. Before the bridge all forward height slopes relative to the original seed are strictly greater than one, by 3^20>2^26 and the increasing initial odd run. For s=26 or 25, a continuation of length n survives exactly when every prefix of length i with j_i odd shortcuts satisfies
```
3^(20+j_i) > 2^(s+i)
```
apart from finitely many positive exponents for a fixed cutoff. Indeed the actual affine height has a fixed additive carry for each finite word and tends to the indicated slope relative to the growing positive seed. Equality cannot occur. By the isometry and the odd-slope parity-word bijection, each free binary continuation of length m has relative natural density 2^(−m) among the positive marked exponent indices in its bridge cylinder. No uniform bound on the carry across all cutoffs is needed: at each fixed cutoff there are finitely many words.

The resulting exact survivor density through time t bounds the upper relative density of every fresh smaller join with landing time at least t but strictly before the first drop, simultaneously for all landing times and reverse lengths. The denominators below are 2^(t−27) in the h=2 cylinder and 2^(t−25) in the h=3 cylinder. Entries shown as percentages are rounded; the replay gives exact numerators.

| Through step t | h=2 | h=3 |
| --- | ---: | ---: |
| 73 | 17.954665% | 18.531307% |
| 137 | 1.005137% | 1.084393% |
| 201 | 0.067504% | 0.074085% |

The envelope tends to zero exponentially: the final inequality alone requires an asymptotic odd fraction at least log₃2 > 1/2, so a binomial upper-tail bound applies to the free bits. In particular the set of indices with no first drop has upper relative density zero in each cylinder. This leaves possible exceptional indices and does not prove Collatz or give the density of the joins themselves.

```js
function cut(branch,t){let s=branch===2?26:25;let D=[1n],total=1n;for(let n=1;n<=t-s;n++){let A=Array(D.length+1).fill(0n);let forced=branch===2&&n===1;if(!forced)total*=2n;for(let j=0;j<D.length;j++)for(let b of (forced?[1]:[0,1]))if(3n**BigInt(20+j+b)>2n**BigInt(s+n))A[j+b]+=D[j];D=A;}let a=D.reduce((x,y)=>x+y,0n);return [a.toString(),total.toString(),Number(a)/Number(total)];}
const expected=[
[73,"12634472362463","52160990826153"],
[137,"13047428533486527106707416795910","56304884007870196131719501648639"],
[201,"16164105471534463141499906762968582582514231063416","70959634126931078948582111289905620120469468990450"]];
for(const [t,a,b] of expected) {
 if(cut(2,t)[0]!==a||cut(3,t)[0]!==b)throw Error("wrong count");
 console.log(t,cut(2,t),cut(3,t));
}
```
