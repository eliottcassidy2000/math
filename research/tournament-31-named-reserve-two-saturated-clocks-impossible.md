# The named reserve forbids even two saturated Mersenne clocks

The [unconstrained census](https://github.com/eliottcassidy2000/math/blob/f7237b4c5ef0b01a5df60b68425adf4e660069c3/research/tournament-31-three-mersenne-leaves-exact-steiner-completion.md) gives 62,000 Steiner systems with 150 progression blocks. [The named reserve test](https://github.com/eliottcassidy2000/math/blob/aa6c548a4952cb0d18b7f78592035d0d8d0b5f7f/research/tournament-31-mixed-maxima-excluded-by-named-clock-reserve.md) excludes 150. In fact it excludes 149 as well: the named 930-triangle reserve admits **at most 146 progression blocks** in any Steiner system.

Let X,Y,Z be unit clocks represented by 1,3,5, oriented by their positive five step sizes. The reserve's mixed types are XXY, YYZ, ZZX. There is a second constraint beyond these multiplicities: the two same-color edges of a legal mixed triangle always point *both toward* or *both away from* their common vertex. They never form a directed two-step path. This is verified by checking all translated corners `{0,a⋅2^i,a⋅(2^i+2^j)}` with a=1,3,5 and i≠j; all are absent. That tests both orders. Repeated i would give a progression rather than a mixed triangle.

If a clock has the maximum of 50 progression blocks, its missing pairs form one oriented rainbow 5-cycle. Therefore no allowed mixed triangle can use two of those pairs. If two clocks are saturated, choose their order A,B so the permitted mixed types are AAB, BBC, CCA. Both AAB and BBC are impossible by the local constraint, but these are the *only* mixed types containing a B edge. The five missing B edges cannot be repaired. Thus at least two clocks are deficient.

Finally, give pair colors X,Y,Z the charges 0,1,2 mod 3. Each mixed triangle has charge 1, every progression charge 0, and the full pair target has charge 0 (155 pairs of each color). The mixed count must therefore be a multiple of three. If k=150−number of progression blocks, then the mixed count is 5+k, so k≡1 mod 3. Since k≥2 by the saturation obstruction, necessarily k≥4. At 146 the only possible deficiency profiles, up to cyclic rotation, are (1,1,2), (1,2,1), and (0,1,3). For the last type, the full first clock has no repeated-color triangles; the pair counts then force the remaining two deficiencies to be 1 and 3 in that order. Attainment at 146 is not established.

## Sixty-corner exact replay

The named reserve is the complement of the translates of the following 23 cyclic banks, as in the [physical-symmetry certificate](https://github.com/eliottcassidy2000/math/commit/64e034052524c7c60357b85ed38e0f6f44eb5157).

```js
const P=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const key=t=>t.slice().sort((a,b)=>a-b).join(",");
const gone=new Set();
for(const B of P)for(const T of B)for(let s=0;s<31;s++)
 gone.add(key(T.map(x=>(x+s)%31)));
if(4495-gone.size!==930)throw Error("not the named reserve");
for(const a of [1,3,5])for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i!==j)
 if(!gone.has(key([0,a*2**i%31,a*(2**i+2**j)%31])))
  throw Error("a positive mixed corner survived");
```
