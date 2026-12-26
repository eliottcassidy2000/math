# Exactly nine noncirculant zero-halo tournament classes at order 25

26 December 2026. Extend [the zero-halo regularity and pair-swap criterion](https://github.com/eliottcassidy2000/each-problem/commit/91a64aedc871055631269988ec2980669056d624). At every odd order n>=7, a zero-halo tournament is regular, and each pair u,v can be interchanged by an anti-automorphism. That criterion yields a full group reduction at prime-square order:

**Theorem.** Every zero-halo tournament at odd order n>=7 is vertex-transitive, so its automorphism group has order divisible by n. At order p^2 for odd prime p it is a Cayley tournament over either C_(p^2) or C_p x C_p. Conversely all Cayley tournaments over these abelian groups are zero-halo. In particular all zero-halo order-9 tournaments are circulant, while at order 25 there are **exactly nine noncirculant zero-halo isomorphism classes**, eight with automorphism group C_5 x C_5 and one with automorphism group of order 75. This last census needs only 4096 skew direction sets and 480 linear maps, not all order-25 tournaments.

## 1. Pair swap implies vertex transitivity

Let G be the ordinary automorphism group, A the set of anti-automorphisms, one nonempty coset of G. For a fixed vertex u the set of images A u is a single G-orbit (since A=G a for any a in A). By the pair-swap criterion it contains every v!=u. If G were not transitive, its orbit containing at least n-1 vertices would have size exactly n-1 and the remaining orbit would be one singleton. But taking a vertex from the large orbit in place of u then forces its anti-image orbit to contain both the singleton and another large-orbit vertex, impossible. This works for n>=3.

An anti swapping a specified pair can furthermore be chosen involutory: G has odd order because any involutory automorphism would reverse a transposed arc. If f is an anti swapping the pair, f^2 in G has odd order d. Then f^d is an involutory anti still swapping the pair, and it fixes exactly one vertex (odd order n forces at least one fixed vertex, and two fixed vertices would leave their oriented arc unchanged).

All abelian Cayley tournaments satisfy pair-swapping: choose one of d,-d for every nonzero difference; x->u+v-x reverses every oriented difference and interchanges the two named vertices. More generally a conjugacy-invariant skew connection set in any odd-order group gives the same result via x->u x^(-1) v: left and right translations preserve arcs and inversion reverses them. Such sets exist since no nonidentity element of an odd group is conjugate to its inverse (the induced action of a hypothetical conjugator on the cyclic subgroup would have an even orbit order).

## 2. Prime-square transitive group reduction

Let G be any transitive permutation group of degree p^2, P a Sylow p-subgroup containing a Sylow p-subgroup of one point stabilizer. The orbit-stabilizer formula makes P transitive. If P contains an element of order p^2 it is a p^2-cycle, giving regular cyclic action. Otherwise all nonidentity elements of P have order p, because on p^2 names no p-power permutation can have order above p^2.

Choose a central element z in P of order p. It is fixed-point-free: if it fixed one point, centrality and transitivity force it to fix all. Its p orbits of size p are permuted transitively by P. There is g in P acting as a p-cycle on these p blocks, because the image of P on p blocks is a transitive p-subgroup of S_p. This g has order p and commutes with z. They generate a regular elementary abelian subgroup of order p^2, acting transitively on blocks and within them. Thus every transitive tournament at prime-square order is Cayley over one of the two stated groups. This reduction does not require classification of finite permutation groups.

For p=3, the 16 elementary-abelian skew sets constitute one GL_2(F_3) orbit, represented by {1,3,4,5} in the encoding x+3y. Its tournament is the lexicographic product of two directed triangles; it admits a 9-cycle automorphism by advancing the block coordinate and carrying into the within-block coordinate at a wrap. Hence the elementary-abelian branch adds no noncirculant class at order 9.

## 3. Full F_5^2 atlas

Encode (x,y) by x+5y, choose the smaller integer in each pair {v,-v} as the initial representative, sorted increasingly. A mask w switches those choices at its set bits. GL_2(F_5) has (25-1)(25-5)=480 elements. Its exact orbits on the 2^12=4096 skew sets are the following; the representative is the least mask in its orbit.

To audit the ordinary group larger than translation, distinguish the root 0, put all other vertices in a second color, and iteratively refine each color by its counts of outgoing neighbors in each old color. Every root-fixing automorphism must preserve every color. The table reports number of colors at every strict refinement stage and the exact order of the root stabilizer (backtracking over final colors with all arc tests). Translation is already transitive.

|mask|GL orbit size|refinement profile|root stabilizer order|
|---:|---:|---|---:|
|0|96|2,3,9|625|
|4|480|2,3,15,21,25|1|
|12|480|2,3,13,25|1|
|13|480|2,3,11,25|1|
|28|480|2,3,15,25|1|
|29|480|2,3,13,25|1|
|60|480|2,3,15,21,25|1|
|132|480|2,3,11,25|1|
|137|480|2,3,9,25|1|
|157|160|2,3,9|3|

Eight rows refine to singleton classes; their ordinary automorphism group is exactly translations. For mask 157 the final classes are the root plus eight triples,
[1,10,19], [2,8,20], [3,5,22], [4,11,15], [6,7,17], [9,12,14], [13,23,24], [16,18,21].
The root stabilizer is of order 3 by exact backtracking (76 search nodes). Even without backtracking its order divides (3!)^8, so has no factor 5. Hence in all nine nonzero representatives translations form a Sylow 5-subgroup, and it is elementary abelian. A cyclic order-25 subgroup cannot exist, by Sylow conjugacy. They are noncirculant. The mask-zero tournament C_5[C_5] does have a cyclic regular automorphism: move y to y+1 mod5 and add one to x precisely at the wrap. The quotient and all blocks have the directed pentagonal Cayley orientation with differences 1,2. It therefore contributes no noncirculant class.

Why are the nine GL orbits also nine distinct unlabelled tournament isomorphism classes? Any isomorphism between two of these nine transports the translation Sylow to a Sylow of the target. Compose it with an ordinary automorphism of the target to conjugate that image to the target translation subgroup, using Sylow conjugacy. The resulting isomorphism normalizes the regular translation group. Its normalizer is exactly the affine group: translate its image of 0 back to 0, then conjugation of translations shows the map is additive, hence F_5-linear. Therefore the two direction sets are in the same GL orbit. This checks the isomorphism issue rather than merely counting marked Cayley presentations.

For example mask 4 has direction set [1,2,20,6,7,8,9,10,11,12,13,14]. Its group has order 25 and exponent 5, while every circulant order-25 tournament has an automorphism with order 25. This is a small direct noncirculant zero-halo witness.

## 4. Self-contained census replay

Python below repeats the modular direction orbit and the literal rooted color checks. For the two nonsingleton refinements, enumerating all color-preserving rooted adjacency-compatible permutations counts the full stabilizer; the executed JavaScript version had 4685 and 76 recursive nodes respectively.

```python
from itertools import product
def atlas(p):
 n=p*p
 def neg(x): return (-x%p)+p*(-(x//p)%p)
 def sub(x,y):return (x%p-y%p)%p+p*((x//p-y//p)%p)
 reps=[i for i in range(1,n) if i<neg(i)]
 idx={x:(i,s) for i,v in enumerate(reps) for s,x in enumerate((v,neg(v)))}
 G=[[((a*(x%p)+b*(x//p))%p)+p*((c*(x%p)+d*(x//p))%p)
      for x in range(n)] for a,b,c,d in product(range(p),repeat=4) if (a*d-b*c)%p]
 seen=set();rows=[]
 for w in range(1<<len(reps)):
  if w in seen:continue
  D={neg(x) if w>>i&1 else x for i,x in enumerate(reps)}
  O={sum(idx[g[x]][1]<<idx[g[x]][0] for x in D) for g in G}
  assert w==min(O)
  seen.update(O)
  out=[{j for j in range(n) if sub(j,i) in D} for i in range(n)]
  C=[0]+[1]*(n-1);sizes=[2]
  while True:
   keys=[(C[i],tuple(sum(C[j]==c for j in out[i]) for c in range(sizes[-1]))) for i in range(n)]
   m={};E=[m.setdefault(x,len(m)) for x in keys]
   if len(m)==sizes[-1]:break
   C=E;sizes.append(len(m))
  cls=[[j for j in range(n) if C[j]==C[i]] for i in range(n)]
  order=[0]+sorted(range(1,n),key=lambda i:(len(cls[i]),i))
  f={0:0};used={0}
  def rec(k):
   if k==n:return 1
   i=order[k];v=0
   for j in cls[i]:
    if j not in used and all((l in out[i])==(f[l] in out[j]) for l in order[:k]):
     f[i]=j;used.add(j);v+=rec(k+1);used.remove(j);del f[i]
   return v
  rows.append((w,len(O),sizes,rec(1)))
 assert len(seen)==1<<len(reps)
 return rows
assert atlas(3)[0][:3]==(0,16,[2,3,5]) and len(atlas(3))==1
assert atlas(5)==[(0,96,[2,3,9],625),(4,480,[2,3,15,21,25],1),
 (12,480,[2,3,13,25],1),(13,480,[2,3,11,25],1),(28,480,[2,3,15,25],1),
 (29,480,[2,3,13,25],1),(60,480,[2,3,15,21,25],1),(132,480,[2,3,11,25],1),
 (137,480,[2,3,9,25],1),(157,160,[2,3,9],3)]
```

## Connections and scope

The historical [zero-halo alternation extrapolation](https://github.com/eliottcassidy2000/math/commit/cd7cf2a5bac82bdf54e2c13001ac107c73f505a8) was based on small orders; the new classes show that even the cyclic-Cayley description ceases to be complete at prime-square order. The [prescribed one-seam port criterion](https://github.com/eliottcassidy2000/math/commit/36bb46848466f52f854f00a9263419441424512c) and [six-mode marked path-cover shells](https://github.com/eliottcassidy2000/math/commit/94a7848080db4d994e48b6c6cd2547a386a452c5) illustrate why named relabeling symmetry and scalar Hamilton counts must be separated. More directly, the [zero-halo metagraph result](https://github.com/eliottcassidy2000/each-problem/commit/91a64aedc871055631269988ec2980669056d624) supplies the exact pair-swap criterion being lifted. This is a classification of order-25 noncirculant zero-halo boards, not a classification at general composite orders or a Chan–Pak conjecture result.
