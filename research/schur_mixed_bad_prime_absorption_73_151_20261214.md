# A mixed packet absorbs the defects of two individually imperfect prime strata

Apply the [six-class cube-root packets](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) without a good prime. Let g=73·151=11023. Doubling has orders 9 and 15, and 45 on units mod g. Thus the pure strata have 8 and 10 orbits, neither divisible by three, and the mixed stratum has 240. All are odd. Despite the two pure defects, **all 258 orbits have a perfect Schur packing**, so the [short-hop theorem](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) gives exactly (m+1)/2−43 at this terminal gcd, for either cap three or four. The old two-report optimum is (m+1)/2−129.

## Why the mixed packet exists

Whenever odd d has at least two distinct prime factors, all 1 mod 3, and doubling has odd order modulo d, CRT supplies at least four roots of X²+X+1. The doubling group, being cyclic, has at most two nonidentity elements of order three. Choose a root outside it. Its class and minus one generate a six-element subgroup of the unit-orbit quotient. Every coset of this subgroup splits into the two cube-root Schur triples. This holds even when *each* local doubling group contains its local primitive cube roots: the simultaneous CRT phases need not be powers of one shared doubling. No prime-factor stratum assumptions are needed for the assertion on units.

## An actual absorption move

Here choose omega=3203. Of the 40 ordinary packets on the mixed stratum, leave the one through the identity open. On the 73 stratum use (5,66,71),(11,43,54), multiplied by 151, leaving the orbits represented by 1 and 3 mod 73. On the 151 stratum use (7,31,38),(11,149,9),(15,55,70), multiplied by 73, leaving the orbit represented by 3 mod 151. Then replace the *two* ordinary triples in the open unit packet by these *three*:
    6501+5730=1208,
    2189+3473=5662,
    5512+7592=2081          (mod 11023).
The mixed sides are precisely the six different orbit classes in the open packet. The pure sides 1208,3473 and 7592 hit the three omitted orbits. This does not merely count mixed strata: it physically shares them to close the pure residues.

```js
const g=11023,w=3203,C=new Int32Array(g).fill(-1),A=[];
for(let x=1;x<g;x++)if(C[x]<0){
 let r=[];for(let y=x;C[y]<0;y=y*2%g){C[y]=A.length;r.push(y)}A.push(r)
}
if(A.length!==258||A.some(a=>!(a.length%2))||(w*w+w+1)%g!==0||C[w]===C[1])throw Error("clock");
const T=[[5,66,71],[11,43,54]].map(a=>a.map(x=>x*151))
 .concat([[7,31,38],[11,149,9],[15,55,70]].map(a=>a.map(x=>x*73)));
T.push([6501,5730,1208],[2189,3473,5662],[5512,7592,2081]);
let visit=new Set;
for(let x=1;x<g;x++)if(x%73&&x%151&&!visit.has(C[x])){
 let packet=[x,x*w%g,x*w%g*w%g].flatMap(y=>[y,g-y]);
 for(const y of packet)visit.add(C[y]);
 if(C[x]===C[1])continue;
 T.push([packet[0],packet[2],packet[5]],[packet[1],packet[3],packet[4]]);
}
let used=new Set;
for(const [x,y,z] of T){
 if((x+y-z)%g)throw Error("Schur sum");
 for(const s of [x,y,z]){if(used.has(C[s]))throw Error("duplicate orbit");used.add(C[s])}
}
if(T.length!==86||used.size!==258||visit.size!==240)throw Error("coverage");
```

The zero register remains reserved for the direct route as in the original theorem. This is one exact composite-clock construction; it does not claim absorption across every pair of imperfect prime strata.
