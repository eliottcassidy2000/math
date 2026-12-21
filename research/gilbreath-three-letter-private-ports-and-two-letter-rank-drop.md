# Three output differences name the raw port

Finite exact theorem, extending the uniform-menu seam result and Shannon's individual-incidence distinction. Let L_k(s) be the length-k absolute-difference words starting from s in finite integer menu S (each later raw value independently in S). Reverse the left word at a seam. Its Boolean support is the union over s of L_a(s)×L_b(s).

Normalize min S=0,max S=D. If S differs from D−S, choose b∈(D−S)∖S. Then (s,D,b) is possible from s alone: the middle D forces the first intermediate to be 0 or D, the last b forces the second intermediate to be D (b is available from D but not 0), hence the first was 0 and the start was s. Appending zero differences extends this private selector to any greater length. Thus ≥3×≥3 asymmetric rank has a simple identity-submatrix proof. For symmetric S, (s,D) selects exactly the reflection orbit {s,D−s}; mates have identical languages forever.

## Mixed 2×3 theorem

For asymmetric S, Boolean rank is exactly |S| once one shore has ≥3 differences and the other ≥2. Use the private word on the long shore to name s. On the short shore:
- for a singleton reflection orbit (including an unpaired value), choose O_s=(s,D), selecting s;
- for a paired orbit s,t=D−s, put r=max(s,D−s). First distance r at either mate forces its far endpoint. The two endpoint second-distance sets S and D−S are distinct and equicardinal. Choose b_s present only at the far endpoint of s and b_t only at that of t. Then (r,b_s),(r,b_t) distinguish the mates.

The cells (private(s),short(s)) make a fooling set of size |S|. Between distinct paired orbits with different r, the smaller-r state cannot read the larger first distance. Between mates the chosen words are mutually forbidden. If either orbit is singleton, its O_s forbids the cross-cell. Native ports give the matching cover. Symmetric S instead has rank ceil(|S|/2) with both shores ≥2, by orbit selectors.

## Sharp failure at 2×2
S={0,1,2,4,5,6,7}. At 3×2 rank=7; at 2×2 rank=5. Both reflected pairs (1,6),(2,5) may be merged. The only potentially new words are crosses of L_2(s)∖L_2(t) with L_2(t)∖L_2(s). Direct checks (64 and 9 pairs respectively) find every such cross already supported by a third native port. Safe individual merges commute at this fixed seam, since one unions their rectangles. Five ports suffice.

For the matching lower bound use (O_s,O_s) per nonendpoint orbit and two private diagonal words at endpoints, with first distance D and a second distance in S∖(D−S) or its reverse. These two words uniquely name their respective endpoints and the five diagonal cells form a fooling set. Thus arbitrary fresh states cannot beat five. Appending a single difference to one shore forces the 5→7 jump.

Replay:
```js
const S=[0,1,2,4,5,6,7];
const L=new Map(S.map(s=>[s,new Set(S.flatMap(x=>S.map(y=>`${Math.abs(s-x)},${Math.abs(x-y)}`)))]));
for(const [s,t] of [[1,6],[2,5]]) {
 const A=[...L.get(s)].filter(x=>!L.get(t).has(x));
 const B=[...L.get(t)].filter(x=>!L.get(s).has(x));
 for(const a of A)for(const b of B)
  if(!S.some(x=>L.get(x).has(a)&&L.get(x).has(b)))throw Error('forbidden cross');
 console.log(s,t,A.length*B.length);
}
```
Among menus in [0,10] containing 0 and nonsymmetric, first safe native two-letter merge occurs at size seven (finite census). For odd D=7,9,…,41, S=[0,D] minus {(D−1)/2}, exact checking permits all nonendpoint reflected pairs to merge, giving rank (D+3)/2 versus D at 3×2. This extended family is checked only through 41, not proved generally.

## Archive transfers
- [Antipodal loneliness](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/07-reflections/loneliness-is-antipodally-paired.md): even distances collapse sign orbits; one asymmetric endpoint distance splits them explicitly.
- [Affine M3c mark recovery](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/m3c-affine-mark-recovery-nonunit-frieze-exact-fiber.md): determinant frame observation does not identify the marked common affine chart. The private word compiler similarly names a port without needing to recover the full path.
- [Summand graph / Zeckendorf](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/07-reflections/summand-graph-fermat-zeckendorf.md): fixed-sum partner involution s↦D−s with the middle site fixed. Only that pairing observation is transferred, not the corrected depth claims.

These are exact uncertainty-language facts for uniform menus. Consecutive prime gaps have nonuniform correlated menus; proving the global conjecture requires controlling their actual compatible input language.

## All-height central-hole theorem (extension)

For every odd D=2h+1 with h≥3, let S={0,…,D}∖{h}. At a 2×2 seam the exact Boolean rank is h+2=(D+3)/2. At 3×2 it is D. Thus the compression factor tends to two but fails after one more output letter.

Proof: The two-step word (a,b) starting at z can use z+a or z−a provided this intermediate belongs to
    X_b={x in S : x+b in S or x−b in S}.
For b≥h+2, X_b=[0,D−b]∪[b,D] is reflection invariant, hence such words cannot distinguish paired raw ports. For 0≤b≤h, the complement of X_b in [0,D] consists of h and possibly h−b (only when 2b>h) and h+b (only when 2b>h+1). For b=h+1 the complement is {h,D}. In particular whenever it has more than one point their spacing is >h/2, and any interval of length less than h contains at most two of them.

Fix a paired orbit s,t=D−s with 1≤s≤h−1. Take arbitrary exclusive words w∈L_2(s)∖L_2(t), v∈L_2(t)∖L_2(s). Write their first differences a,c, both ≤t. Their second differences are ≤h+1 by the reflection observation. For each candidate raw z in the high band [t,D], both z−a,z−c are in [0,D]; neither z itself nor any point in the band is the deleted central value. Each word fails at at most two sites in this band, since the intermediate traverses an interval of length s<h. If s≥4 the band has ≥5 sites and there is a shared start. For s=2 or 3 with h≥2s, each complement has spacing >s, each word fails at most once, and again there is a shared start.

For s=1, the high endpoint D itself works. The word w fails at t=D−1, so t−a belongs to the complement of its X_b; D−a is adjacent and cannot be another deleted point (spacing >1 for h≥3). The word v fails at s=1, so 1+c belongs to the complement of its own X_b. If v also failed at D, then D−c would be another deleted point or equal to 1+c. These two deleted values would sum to D+1=2h+2. No complement of the specified form contains such a pair, including repetition: for b≤h the offsets from h would sum to 2, forcing b=1 or 2 and a positive deleted offset, which requires 2b>h+1 and is impossible at h≥3. For b=h+1 the two gaps are h and D and none of their pair sums equals 2h+2. Thus D reads both words.

Only (h,s)=(3,2),(4,3),(5,3) remain, because the band proof covers s≥4 and h≥2s. The following tiny exhaustive checks close them (and also verify all pairs for D=7,9,11):
```js
for(const h of [3,4,5]) {
 const D=2*h+1,S=Array.from({length:D+1},(_,i)=>i).filter(i=>i!==h);
 const L=new Map(S.map(s=>[s,new Set(S.flatMap(x=>S.map(y=>`${Math.abs(s-x)},${Math.abs(x-y)}`)))]));
 for(let s=1;s<h;s++){
  const t=D-s,A=[...L.get(s)].filter(x=>!L.get(t).has(x)),B=[...L.get(t)].filter(x=>!L.get(s).has(x));
  for(const a of A)for(const b of B)if(!S.some(x=>L.get(x).has(a)&&L.get(x).has(b)))throw Error('bad');
 }
}
```
Therefore every interior paired orbit safely merges. There are h−1 of these, and the endpoint pair must stay separate (private two-letter selectors) while h+1 is unpaired. The cover has h+2 ports and the orbit/endpoint fooling set from the preceding example proves optimality. The two small holes D=3,5 are excluded from the formula's proof (D=5 has a genuine incompatible pair, S={0,1,3,4,5}, w=(4,2),v=(1,2)). This completes the infinite family within the formal menu model.
