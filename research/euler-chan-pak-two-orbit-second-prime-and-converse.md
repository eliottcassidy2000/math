# The second two-orbit prime is a unique self-converse strong tournament

The [global two-orbit threshold](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md) is 2,158,693. The next prime on this same nonrigid lane is **2,163,467**, with exactly **one** strong witness up to isomorphism having at least two moved seven-orbits. Unlike the first two classes, it is self-converse.

The upper witness has two copies of the Paley seven-tournament, with allowed internal differences {1,2,4}, and the cross mask {0,1}. An explicit anti-isomorphism interchanges the shores and negates each cyclic label. Internal differences change sign. For cross arcs, interchanging shores and negating both labels preserves the tested difference, exactly as needed when reversing the direction. This uses the *same* chart on both sides. The map has order two, but is not an automorphism of the tournament.

For minimality and uniqueness, the earlier global ceiling arguments still apply up through this slightly higher target: a mixed fixed outsider costs at least 2,695,086 in H/7; a strong extension by uniform outsiders costs at least 10,739,056; a third moved orbit costs at least 117,458,425. If all masks are uniform, 49 divides H. Thus only the two interacting shores need be checked. Here is the full prime output of the fourteen-vertex census, with canonical mask keys as in the linked code:
```
2158693  123|135|103, 123|135|12
2163467  124|124|10
3513421  123|356|112, 123|356|113
3520009  123|124|100, 123|124|102
3550843  123|123|112
```
The last three rows are only the fourteen-vertex output, not a claim of no intervening larger witnesses. Replace the final return in the linked replay with:
```js
const P=new Map;
for(const [l,r,z,h] of all)if(prime(h)){
 if(!P.has(h))P.set(h,new Set);
 P.get(h).add(canon(l,r,z));
}
return [...P].sort((a,b)=>a[0]-b[0]).map(([p,s])=>[p,[...s].sort()]);
```

For the unique second witness, the automorphism group is C7 as before. Adjoining the explicit anti-isomorphism gives a dihedral group of order 14 acting by automorphisms and anti-automorphisms: swapping and negating conjugates rotation to its inverse. This is a marked symmetry dictionary, not an automorphism-tower loop. The path action is the relevant one: ordinary automorphisms preserve directed order, while anti-automorphisms must be combined with path reversal.
