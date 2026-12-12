# Associativity across both carry planes lowers the signed relay ceiling to 43/72

For the signed Sunrise visible unit group at every depth \(k\ge3\), a single choice of representatives in the two-bit intrinsic extension can multiply correctly on at most
\[
 \boxed{\frac{43}{72}=\frac58-\frac1{36}}
\]
of ordered pairs. This improves [Heraclitus's 347/576 bound](https://github.com/eliottcassidy2000/math/commit/3fa723d19f2a4e1d38a4ce7a6740aa5594091448), which used associativity in the even–even block. The new step is to apply the **same** associative test across both carry planes, including the odd units that exchange them. This is an upper bound, not a matching section or a theorem about the full geometric Tate algebra.

## The correct composable color domain

Use [Ramanujan's two conjugate carry planes](./ramanujan_signed_square_conjugate_planes_uniform_agreement_20261212.md), \(W_0,W_1\). A visible unit g has parity \(\epsilon(g)\in\mathbb Z/2\); it conjugates \(W_t\) to \(W_{t+\epsilon(g)}\). A packet \(gW_t\) is therefore an arrow with source t and target \(t+\epsilon(g)\). Discarding the source would lose the plane on which the gauge's four-sum is read. With the source included, two arrows compose associatively:
\[
 (xW_{t+\epsilon(y)})(yW_t)=xyW_t .
\]
Indeed moving the left plane past y conjugates it to the right plane, so the result is independent of either representative. This is a two-object groupoid, i.e. a domain where each packet can be composed only with packets meeting its marked source or target. The ordinary curvature rules apply without introducing a new coordinate convention: conjugation between planes preserves the marked square carries, and the adjustment it induces between reference lifts is linear.

Color each arrow by the two-bit sum of its four section corrections. By [the exact small cell table](./nemenyi_sunrise_signed_relay_uniform_global_gap_20261212.md), a multiplication cell can score ten out of sixteen only if the three colors are a permutation of 0,1,2. Merge color 3 into 0 as before: the resulting three-color rainbow condition is **necessary**, and any non-rainbow cell loses at least one success. Sample t uniformly and elementary operands x,y uniformly and independently from G, then read the two composable arrows and their product. For each t, these are uniform 4-by-4 cells from the corresponding plane partition of all ordered group pairs.

## Associativity in the full two-plane domain

Write \(f(x,y)\) informally for the color of an arrow when its source is determined by its position in a composable word. Let \(\delta\) be the chance that the sum of the three colors in a uniform composable pair is nonzero in \(\mathbb F_3\). For a uniform composable triple x,y,z, form the four pair equations for \((x,y),(y,z),(xy,z),(x,yz)\). Each individual pair has the same sampling law: products of two independent uniform units are uniform, and translating the uniformly chosen source by a parity does not alter its distribution. If all four equations hold, the two expansions for the color of xyz force the colors of the **outer** arrows x and z to agree, exactly as in the even-group argument.

Denote the color distributions by a,b in source plane 0 with even, odd parity, and by c,d in plane 1 with even, odd parity. Put \(u=(a+b+c+d)/4\). In a uniform composable triple the colors of the outer arrows x and z are independent with distribution u. To see this, fix the final starting source t and the parity of z. The parity of the independent middle arrow y is fair, so the source \(t+\epsilon(z)+\epsilon(y)\) for x is uniform independently of the source and parity data for z. The parity of x is independently fair too. Conditional on those data, x and z are independently sampled units in their respective parity classes. Consequently
\[
 \delta\ge \frac{1-\|u\|^2}{4}.
\]

To turn this into a rainbow bound, let s be the average of the three pairwise color-coincidence probabilities in a composable pair and its output (each of the three comparisons has weight one third). The eight conditional triples of distributions are
\[
 (a,a,a),(b,a,b),(c,b,b),(d,b,a);
 \qquad(c,c,c),(d,c,d),(a,d,d),(b,d,c).
\]
Within each block every pair of arrows has independent marginal draws: with parities fixed, \((x,y)\), \((x,xy)\), and \((y,xy)\) are all uniform products of their group parity cosets, and the designated source for each is fixed. Thus s is the sum of the 24 dot products in this display divided by 24. Expanding gives the useful exact identity
\[
 s=\|u\|^2+\frac{\|a-c\|^2}{16}+\frac{\|b-d\|^2}{48}.
\]
For colors in \(\mathbb F_3\), an equation fails precisely when two colors coincide and the third differs. An all-equal triple contributes three coincidences; a two-equal triple contributes one; a rainbow has none. Hence \(\Pr(\text{not rainbow})=s+2\delta/3\). Combining the bounds proves
\[
 \Pr(\text{not rainbow})
 \ge \frac16+\frac56\|u\|^2+\frac{\|a-c\|^2}{16}+\frac{\|b-d\|^2}{48}
 \ge\frac49.
\]
Every such cell loses at least one of the sixteen possible successes relative to 5/8, proving \(5/8-(4/9)/16=43/72\). The imbalance terms are retained: a difference between the two plane populations worsens the bound rather than creating an opportunity to choose favorable plane partitions separately.


## A stability bound with all four colors retained

[Ramanujan independently obtained the same uniform ceiling by the carry groupoid](https://github.com/eliottcassidy2000/math/commit/e5dd1396f048d9e92483953705d76c33d8738b33). The exact imbalance identity above also quantifies when this bound is particularly far from tight. Let \(u=(u_0,u_1,u_2,t)\) now be the **unmerged** pooled color law, with t the fraction of forbidden color 3. Write a,b,c,d for the four unmerged populations. For a zero-sum four-vector v define
\[
 J(v)=v_0^2+v_1^2+v_2^2+\tfrac13v_3^2.
\]
Let \(\omega\) be the probability of a cell whose three original colors contain exactly one forbidden color and two distinct allowed colors. Actual agreement is bounded above by
\[
 \frac{43}{72}-\frac1{16}\left[
 \frac59 t^2+\frac56\sum_{j=0}^2\big(u_j-(1-t)/3\big)^2
 +\frac{J(a-c)}{16}+\frac{J(b-d)}{48}+\frac{\omega}{3}
 \right].
\]
In particular a section within \(\epsilon\) of the uniform ceiling can have at most \(12\sqrt{\epsilon/5}\) of packet arrows in the forbidden color, and cannot have a large plane imbalance.

For the proof, choose the merge target of color 3 uniformly among 0,1,2 and apply the preceding estimate to each merged coloring. The average of the three squared pooled norms is \(1/3+(2/3)t^2+\sum_{j=0}^2(u_j-(1-t)/3)^2\). For each zero-sum v, its average squared norm after merging is \(J(v)\), by expanding the cross term \(2v_3\sum_{j<3}v_j/3=-2v_3^2/3\). Finally a merged rainbow is either a true allowed rainbow or arises from exactly one forbidden color and two distinct allowed colors, surviving precisely one of the three merges. Three colors with two forbidden entries cannot produce a merged rainbow. Thus the actual necessary condition for a ten-success cell loses an additional \(\omega/3\) beyond the averaged merged test. This preserves the full histogram and supplies more information than the scalar bound alone.

## Exact control

Check the groupoid color constraints on every coloring for cyclic groups of orders two and four with their parity action, and on 2,048 deterministic colorings for the dihedral group of order eight. These 8,690 controls check all four associativity tests, independence of the outer arrows, the coincidence lower bound, and the final rainbow inequality. The proof uses the general marked unit group, not a truncation to these examples.

```js
let seed=0x85af31;
const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
const Examples=[
 [2,(x,y)=>(x+y)%2,x=>x%2,3**4],
 [4,(x,y)=>(x+y)%4,x=>x%2,3**8],
 [8,(x,y)=>((x>>2)^(y>>2))*4+((x+(x&4?-y:y))&3),x=>x>>2,2048]];
let audits=0;
for(const [n,mul,eps,trials] of Examples)for(let i=0;i<trials;i++){
  const f=Array.from({length:2*n},(_,j)=>n<8?Math.floor(i/3**j)%3:rnd()%3);
  const color=(x,L)=>f[x+n*L],eq=(x,y,L)=>(
     color(x,L^eps(y))+color(y,L)+color(mul(x,y),L)
  )%3===0;
  const pop=[0,0,0];for(const x of f)pop[x]++;
  const sNum=pop.reduce((v,x)=>v+x*x,0);
  let d=0,bad=0,pair=0,nc=0;
  for(let L=0;L<2;L++)for(let x=0;x<n;x++)for(let y=0;y<n;y++){
    const a=color(x,L^eps(y)),b=color(y,L),c=color(mul(x,y),L);
    pair+= +(a===b)+ +(b===c)+ +(a===c);
    d+=!eq(x,y,L);bad+=new Set([a,b,c]).size<3;
    for(let z=0;z<n;z++){
      const from=L^eps(z)^eps(y),diff=color(x,from)!==color(z,L);
      if(diff){nc++;if(eq(x,y,L^eps(z))&&eq(y,z,L)&&eq(mul(x,y),z,L)&&eq(x,mul(y,z),L))throw Error("assoc");}
    }
  }
  if(2*nc!==n*(4*n*n-sNum)||4*d*n<nc||2*pair<3*sNum||3*bad!==pair+2*d||9*bad<8*n*n)throw Error([n,i,d,bad,pair,nc]);
  audits++;
}
console.log({audits});
```
