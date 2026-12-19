# Folded Hamilton paths for every cross mask on two identical seven-orbits

The two self-converse fourteen-vertex witnesses on the [two-orbit prime frontier](https://github.com/eliottcassidy2000/math/blob/2d6d691350e51fb90affe2121591c69451ca09a1/research/chan-pak-sevenfold-two-orbit-first-fixed-outsider.md) have distinct mirror counts. The [Paley prime 2,163,467](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/research/euler-chan-pak-two-orbit-self-converse-path-orbits.md) has 6111 mirror-fixed path classes. The interval-orbit prime **3,550,843** has **7993** mirror-fixed classes and **1,771,425** paired classes (unordered pairs). Both use a dihedral action by rotations and path reversal combined with an anti-isomorphism.

In fact, for two identical cyclic shores, the complete extremal spectrum over the 128 cross masks is as follows. Column w is the number of allowed offsets; the row for 7−w has the same spectrum by swapping the shores, which sends the mask M to the complement of −M.
```
w         interval {1,2,3}                         Paley {1,2,4}
0         175                                      189
1         3115                                     3117
2         6043,6081,6139                            6111
3         7863,7911,7939,7971,7993                  7929,7959,8085
```
The interval maximum 7993 occurs precisely on the seven translates of {0,1,2} at w=3. The Paley maximum 8085 occurs precisely on the seven translates of {0,1,3}, a Fano-plane line system on the seven cyclic positions. Its size-two flatness is also structural: square multipliers {1,2,4}, together with translations, are transitive on unordered pairs in Z/7, since every nonzero difference is a square or minus a square, but not both. At weight three there is no such transitivity; the three displayed values are genuinely different.

## Exact seven-pair DP

The anti-isomorphism takes A_i↦B_(-i) and B_i↦A_(-i); it conjugates rotations to their inverses. On a quotient class fixed by the induced path involution, on its seven representatives the involution acts as j↦c−j, giving exactly one fixed lift. So the number of fixed quotient classes equals the number of fixed whole paths.

Such a path is specified by a directed first half visiting one representative from each of the seven mirror pairs, in any order. Encode that representative by (i,x), with x=0 for A_i and x=1 for B_(-i). Same-shore arcs test j−i or i−j against the fixed skew set depending on x. Cross arcs test −i−j against the mask (or its complement, depending on direction). The admissible last representative of pair i is on shore A precisely when −2i belongs to the cross mask; its middle arc is then legal. Everything following that middle arc is forced by the anti-isomorphism. A subset DP has only 128 masks and at most 14 last states, and needs no scan of the full fourteen-vertex Hamilton-path space.

For the interval witness, use mask {0,1,2}; the non-fixed classes pair as (3550843−7993)/2=1771425. For Paley use {0,1}. The spectrum also includes the two constant masks, which need not give strong tournaments. Translation of the cross mask preserves the folded count: shift the two shores by opposite offsets, so the specified anti-isomorphism is kept and all translations are obtained through the invertible multiplier 2. The named maximizing triple tests are therefore exact, not just total counts.

```js
(function(){
function fold(S,M){const n=7,F=127,D=new Uint32Array(128*14),sel=i=>(M>>((14-2*i)%7))&1;
function arc(i,x,j,y){if(x===y)return S.includes((x?i-j+7:j-i+7)%7);const v=(M>>((14-i-j)%7))&1;return x?!v:!!v;}
for(let i=0;i<n;i++)for(let x=0;x<2;x++)D[(1<<i)*14+2*i+x]=1;
for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let x=0;x<2;x++){
 const q=D[s*14+2*i+x];if(q)for(let j=0;j<n;j++)if(!(s>>j&1))for(let y=0;y<2;y++)if(arc(i,x,j,y))D[(s|1<<j)*14+2*j+y]+=q;}
let z=0;for(let i=0;i<n;i++)z+=D[F*14+2*i+(1-sel(i))];return z;}
const out={};for(const S of [[1,2,3],[1,2,4]]){const stats=[];for(let w=0;w<=7;w++){let xs=[],mx=-1,mn=1e9;for(let m=0;m<128;m++)if(m.toString(2).split('1').length-1===w){const t=fold(S,m);xs.push([t,m]);mn=Math.min(mn,t);mx=Math.max(mx,t);}stats.push([w,mn,mx,[...new Set(xs.map(x=>x[0]))].sort((a,b)=>a-b),xs.filter(x=>x[0]===mx).map(x=>x[1])]);}out[S.join("")]=stats;}
return {out, interval:fold([1,2,3],7),paley:fold([1,2,4],3)};
})();
```
