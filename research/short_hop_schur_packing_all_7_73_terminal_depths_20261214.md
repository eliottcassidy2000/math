# Exact short-hop packing for every terminal gcd 7^a 73^b

The [Schur-orbit route bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) charges one reserve per odd doubling orbit and recovers one extra route per disjoint Schur triple. The [mixed prime lift](https://github.com/eliottcassidy2000/math/commit/1ab02759b9397772385581746e1c7b3b43b4c429) starts from a perfect matching at one prime; the [six-class cube-root packet](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) gives one source of such primes. Neither 7 nor 73 has a perfect base matching (the unit orbit counts are 2 and 8). The mixed clock nonetheless attains the parity upper bound at every depth.

**Theorem.** For terminal gcd g=7^a·73^b, a,b≥0 and g>1, in the cited odd reflection-clock model of size m, the exact optimum with a three- or four-hop cap is
```
(m+1−O)/2 + floor(O/3),       O=2a+8b+48ab.
```
This is a theorem about the finite route packing, not a new Satake or absolute-shtuka assertion.

## Mixed strata without any perfectly matched prime factor

More generally let d have at least two distinct prime factors, all ≡1 mod 3, and let doubling have odd order modulo d. There are 2^r primitive-at-every-prime cube roots ζ by CRT, with r the number of distinct primes. Here “primitive at every prime” means ζ²+ζ+1=0 even over the prime powers; the simple roots lift. The cyclic subgroup H=⟨2⟩ contains at most two nonidentity cube roots. Choose ζ outside H. Its image in the doubling quotient has order three, while −1 has order two in that quotient. The same six-class packet as at a single good prime now splits into the two translated Schur triples
```
v + vζ = −vζ²,    (−v)+(−vζ)=vζ².
```
In particular at 7·73 the cube-root option works by changing the relative CRT phases, even though both local quotient orders are prime to three. The local doubling orders on the two prime-power strata are 3·7^(i−1) and 9·73^(j−1), since 2³−1=7 and 2⁹−1=7·73. Their gcd is 3. Hence every mixed stratum contributes 48 orbits, and the two pure strata contribute 2 or 8 per level. All these orders are odd.

## Three pure levels at a time

For either p=7 or p=73, the ordinary prime-power order growth means ⟨2⟩ contains the principal unit kernel of reduction from p^j to p. Therefore within an additive-order p^j stratum, choosing any unit a and any residue c in a lower stratum makes b=c−a belong to the **opposite** orbit of a: after scaling to units modulo p^j it is −a mod p. The two upper orbits are distinct because −1 is not in ⟨2⟩. For three pure levels, pair opposite orbits in each of the two upper levels, and assign each pair to a distinct orbit in the lowest level. The two upper levels each contribute half as many pairs as there are orbits in the lowest; this tiles all three levels. This also gives the exact pure 7^a packing without a base match (for a remainder of two levels, use one upper pair and one lower orbit).

## Finite remainder patches and assembly

Write a=3u+a₀ and b=3v+b₀ with a₀,b₀∈{0,1,2}. Cover the first a₀ pure 7 levels, first b₀ pure 73 levels, and their mixed rectangle by the certificate at modulus 7^a₀·73^b₀, scaled into Z/g by g/(7^a₀·73^b₀). The empty patch needs nothing; 7 needs nothing; 49 needs the literal triple 1+6=7. The six other patches are below. Group all remaining pure levels in triples and use the preceding construction. Tile every remaining mixed stratum separately with the CRT cube-root packets. Outside the patch every group is perfectly tiled, so the patch's floor(O_patch/3) proves floor(O/3) globally. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) is useful here: preserve the additive-order address before gluing local packets, or a mixed reserve and a pure reserve can be mistaken for the same object.

## Machine-checkable finite patches

The table was found by enumerating legal orbit triples and searching for a packing. The proof needs no optimization or trust in that search: this replay verifies each explicit patch and compares its size to the universal upper bound.
```js
const marks = [
[73,8,[[3,11,14],[9,17,26]]],
[5329,16,[[365,949,1314],[73,3212,3285],[11,208,219],[1,1824,1825],[3,25,28]]],
[511,58,[[29,146,175],[57,438,495],[7,102,109],[3,273,276],[9,33,42],[47,459,506],[39,299,338],[43,420,463],[25,412,437],[83,151,234],[107,366,473],[53,444,497],[1,320,321],[37,381,418],[31,119,150],[11,19,30],[27,335,362],[23,454,477],[59,158,217]]],
[3577,108,[[175,2044,2219],[287,2555,2842],[191,1561,1752],[5,68,73],[61,3353,3414],[11,773,784],[35,2744,2779],[609,889,1498],[15,2239,2254],[19,2508,2527],[7,161,168],[39,1193,1232],[125,1659,1784],[1,3499,3500],[95,2929,3024],[111,399,510],[217,1414,1631],[119,2401,2520],[31,634,665],[25,787,812],[273,3234,3507],[47,1906,1953],[259,1211,1470],[93,2709,2802],[45,487,532],[357,3031,3388],[63,3339,3402],[9,1699,1708],[37,1099,1136],[3,2881,2884],[23,2889,2912],[43,2337,2380],[301,441,742],[51,1281,1332],[55,103,158],[85,1246,1331]]],
[37303,114,[[5,5329,5334],[45,31974,32019],[511,20002,20513],[1533,24236,25769],[1241,13067,14308],[219,15111,15330],[4161,31682,35843],[5767,24382,30149],[9125,25550,34675],[1825,27302,29127],[27,32604,32631],[23,11972,11995],[61,18481,18542],[657,15403,16060],[47,12045,12092],[2847,8103,10950],[55,8997,9052],[1,3430,3431],[1095,29857,30952],[1679,18031,19710],[17,275,292],[13,8906,8919],[223,507,730],[19,1368,1387],[3285,13870,17155],[11,8614,8625],[35,12483,12518],[77,16717,16794],[63,1835,1898],[31,3212,3243],[83,12556,12639],[21,11023,11044],[37,191,228],[75,175,250],[3,69,72],[25,380,405],[59,179,238],[51,363,414]]],
[261121,212,[[525,37303,37828],[75,111834,111909],[1971,7154,9125],[219,142861,143080],[2117,65846,67963],[511,110887,111398],[27083,205422,232505],[6643,118552,125195],[7957,31390,39347],[28105,60809,88914],[20951,109354,130305],[2555,84826,87381],[63,129731,129794],[1679,5621,7300],[3431,97601,101032],[1095,51100,52195],[9709,30149,39858],[189,17374,17563],[1533,242214,243747],[1,31170,31171],[7,13797,13804],[2847,45990,48837],[161,161826,161987],[4453,249003,253456],[581,28546,29127],[6205,210021,216226],[2993,47012,50005],[1387,168630,170017],[53,40316,40369],[77,117453,117530],[385,113568,113953],[15,24002,24017],[657,168484,169141],[4599,32266,36865],[8541,173229,181770],[315,37814,38129],[91,112840,112931],[21,7665,7686],[35,154833,154868],[5475,250025,255500],[55,26006,26061],[147,87745,87892],[19,26626,26645],[45,73,118],[127,133098,133225],[3,74022,74025],[79,219000,219079],[83,3285,3368],[61,53363,53424],[37,6059,6096],[103,87059,87162],[29,113778,113807],[365,33288,33653],[11,128688,128699],[25,13943,13968],[183,3212,3395],[191,80008,80199],[85,10938,11023],[9,2954,2963],[273,2226,2499],[287,1099,1386],[119,2093,2212],[245,2562,2807],[49,301,350],[41,379,420],[5,406,411],[17,468,485],[595,1554,2149],[39,86,125],[13,94,107]]]
];
function orbits(g){
 const id=new Int32Array(g).fill(-1),lengths=[];
 for(let a=1;a<g;a++)if(id[a]<0){
  const j=lengths.length;let len=0,u=a;
  do{id[u]=j;len++;u=2*u%g;}while(u!==a);
  lengths.push(len);
 }
 return [id,lengths];
}
for(const [g,O,triples] of marks){
 const [id,len]=orbits(g),used=new Set();
 if(len.length!==O||len.some(n=>n%2===0)||triples.length!==Math.floor(O/3))throw Error("count");
 for(const [a,b,c] of triples){
  if((a+b-c)%g)throw Error("non-Schur");
  for(const x of [a,b,c]){if(x<=0||x>=g||used.has(id[x]))throw Error("reused orbit");used.add(id[x]);}
 }
}
```
