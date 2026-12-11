# The two Golay repair coordinates encode the parity of the Platonic axes

December 11, 2026. The signed local norms of the [Petersen seam](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md) give one column for each unordered \(3+3\) split of the six dodecahedral axes. Appending two coordinates repairs their rank-one Gram defect and gives the extended ternary Golay code. The new point is that the two coordinates have an exact **transport law**: an odd permutation of the six axes must exchange them, while an even permutation leaves them ordered. The unequal-coordinate repair direction transforms by the sign character.

## Fifteen four-coordinate tests recover the six axes

Represent each split by its oriented sign column \(v_j\in\{1,-1\}^6\), with plus triples, in order,
\[
013,\ 125,\ 024,\ 234,\ 145,\ 035,\ 045,\ 235,\ 134,\ 012 .
\]
These are one equivariant \(A_5\) orientation, indexed by the ten Sylow-three norm lines. Let \(V\) be the resulting matrix and \(C\subset\mathbb F_3^{10}\) its row code; let \(r_i\) denote a row. There are five independent rows and one relation \(\sum_i r_i=0\). In the replay below \(C\) has exactly thirty words of weight four and none of weights one through three.

For any pair \(e=\{i,j\}\) of axes, \(r_i+r_j\) has support \(S_e\), consisting of the four balanced splits that place the axes together. Its two signs give two minimum words. The fifteen supports are distinct and exhaust the minimum words. To see their incidence, for intersecting axis pairs \(e,f\), membership in both supports forces the corresponding three axes to be on the same side, giving exactly one common split. For disjoint axis pairs they must lie on opposite sides; the two leftover axes can be assigned in two ways. Thus
\[
        |S_e\cap S_f|=1\quad\Longleftrightarrow\quad e\cap f\ne\varnothing
        \qquad(e\ne f).
\]
The intersection-one graph is the line graph of \(K_6\). Its six largest cliques are the five-edge stars, so the unlabeled minimum supports reconstruct the axes. The original coordinates are then recovered as the ten \(3+3\) partitions: the pairs \(e\) with a given coordinate in \(S_e\) say precisely which axes are on the same side.

Consequently the permutation of minimum supports induced by any monomial code symmetry comes from a unique axis permutation. All axis permutations really act: move the splits and change the sign at precisely those coordinates whose chosen orientation is reversed. The lift is a homomorphism because orientation reversals compose by multiplying signs. Any remaining diagonal symmetry multiplies the coordinates of one minimum support by a common scalar, since there is only one word line on that support (otherwise subtraction kills one coordinate and gives weight at most three). Every pair of coordinates lies together in some \(S_e\): two different balanced partitions cut six axes into intersection cells of sizes \(2,1,1,2\), and a pair from a size-two cell is together in both. Therefore the leftover diagonal sign is global. We obtain the exact signed monomial group
\[
                         \operatorname{Mon}(C)=\{\pm1\}\times S_6 .
\]
This is an assertion about the ten-coordinate code, not the unmarked automorphism group of the Golay code.

## The transport law on the two extra coordinates

The row Gram is \(J_6\bmod3\). Thus \(\lambda(\sum_i c_i r_i)=\sum_i c_i\) is well-defined, and \(R=\ker\lambda=C\cap C^\perp\) has dimension four. A lift from a permutation of the axes sends axis rows to axis rows, so preserves \(\lambda\). Embed \(C\) as the five-dimensional subcode
\[
         D=\{(x,\lambda(x),\lambda(x)):x\in C\}.
\]
Let \(u=(1,1,0,1,0,0,1,0,0,0)\). Direct dot products give \(u\in C^\perp\), \(u\cdot u=1\), so \(u\) represents the one-dimensional nondegenerate quotient \(C^\perp/R\). On this quotient the signed lift acts by a character of \(S_6\). To distinguish the two possible characters, interchange axes 0 and 1. The transformed vector is \((1,0,0,1,1,0,0,0,-1,0)\), with dot product \(-1\bmod3\) against \(u\). Therefore the character is the sign.

The vector \(w=(u,1,-1)\) is orthogonal to \(D\) and isotropic. Adjoining it gives a self-dual \([12,6,6]\) code, the [extended ternary Golay code](https://www.sciencedirect.com/science/article/pii/0012365X92905692) by the known uniqueness statement. On \(D\) the last two coordinates are equal; on \(w\) they are opposite. Thus an axis permutation with sign \(\epsilon\) acts on the first ten coordinates by its signed lift, and must act on the last pair as identity for \(\epsilon=1\), transposition for \(\epsilon=-1\). This sends \(w\) to \(\epsilon w\) modulo \(D\). Keeping the wrong order would give the *other* self-dual extension of \(D\), not the same code. Indeed \(D^\perp/D\) is a nondegenerate hyperbolic plane over \(\mathbb F_3\): the vectors \((u,1,-1)\) and \((u,-1,1)\) give the two distinct isotropic lines, and these are its only ones. Swapping the new coordinates interchanges those extensions.

In particular the marked subgroup preserving the repair pair and its equal-coordinate subcode is exactly the lifted \(\{\pm1\}\times S_6\). Any such automorphism must act by a ten-coordinate monomial symmetry and its common scalar on the two new coordinates, possibly swapping them. Preservation of the chosen isotropic line then forces precisely the transport rule above. The two slots distinguish the direction of the repair even when their unordered set and all weights agree.

## Exact small replay

~~~js
const plus=['013','125','024','234','145','035','045','235','134','012'];
const V=Array.from({length:6},(_,i)=>plus.map(c=>c.includes(i)?1:-1));
const mod=x=>(x%3+3)%3, u=[1,1,0,1,0,0,1,0,0,0], w=[...u,1,-1];
const dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0));
if(V.some(r=>dot(r,u))||dot(u,u)!==1) throw Error('dual line');
const h={}, H={}, seen=new Set;
for(let n=0;n<3**5;n++){
 const c=Array.from({length:5},(_,i)=>Math.floor(n/3**i)%3);
 const a=plus.map((_,j)=>mod(c.reduce((s,x,i)=>s+x*V[i][j],0)));
 const l=mod(c.reduce((s,x)=>s+x,0)), b=[...a,l,l];
 seen.add(a.join(''));
 const weight=x=>x.filter(Boolean).length;
 h[weight(a)]=(h[weight(a)]??0)+1;
 for(let z=0;z<3;z++){
   const t=weight(b.map((x,i)=>mod(x+z*w[i])));
   H[t]=(H[t]??0)+1;
 }
}
if(seen.size!==243) throw Error('rank');
console.log(h,H);
// {0:1,4:30,6:60,7:120,9:20,10:12}
// {0:1,6:264,9:440,12:24}
~~~

The [one-word relative Frobenius decoder](https://github.com/eliottcassidy2000/math/commit/8ff497e928f6e737fced786d86d9ec92c9b3326e) resolves a different comparison defect: there a mixed word identifies the relative frame; here an explicitly ordered coordinate pair records the sign of axis transport. Both show why retaining only separate readings or an unordered pair can miss a genuine comparison. Neither identifies these repair slots with actual Hodge lines or constructs an absolute shtuka.
