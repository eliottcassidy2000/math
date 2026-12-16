# Seven disjoint quartic unit switches per 159 physical slots

Use the [optimal sixteen-flip unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md), whose positive offsets are ±36,±54,±72,±76 and whose negative offsets are ±35,±59,±65,±79. The centers congruent to **8,35,47,74,101,113,140 modulo 159** give pairwise disjoint translates on the full integer line. Indeed the 7·16 labeled translated offsets are distinct modulo 159. Thus on a designed board, assign the initial bits on those sites independently and use all centers whose supports fit the window. This supplies a consecutive unit interval of size (7/159)L−O(1) on a window of L sites, while reserving only 112/159 of sites asymptotically. Spacing centers by the full template width gives only about L/159 independent units. The claimed period is a construction, not a density optimum.

On an already rounded board there is an exact legal-center computation: intersect, for each of the sixteen offsets p, the available-bit mask for the required incoming sign translated by −p. Take the intersection separately with the above seven center classes. Every surviving center is independently usable without overlap, even with externally reserved sites deleted from the masks. Either sign of the unit can be tested by exchanging which sites must start occupied; choose at most one sign at a given center, since the two sign masks cannot both fit there. This is a certificate of availability, not an assertion that a particular actual prime or decic board contains a match.

```js
const M=159,C=[8,35,47,74,101,113,140];
const E=[36,54,72,76],O=[35,59,65,79];
const p=[...E,...O].flatMap(r=>[-r,r]);
if(new Set(C.flatMap(c=>p.map(x=>(c+x+M)%M))).size!==112)throw Error("reuse");
const bin=(n,k)=>{let v=1n;for(let j=1n;j<=k;j++)v=v*(n-j+1n)/j;return v;};
for(let j=0n;j<=4n;j++){
 const val=Q=>Q.reduce((s,x)=>s+bin(79n+BigInt(x),j)+bin(79n-BigInt(x),j),0n);
 if(val(E)-val(O)!==(j===4n?1n:0n))throw Error("jet");
}
```
