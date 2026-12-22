# Equal regular cycle index, different prime tournament counts at p³

A marked-action counterexample at 27 and 125, extending the level-11 discussion of cyclic versus elementary translation carriers of order 25. This is about labeled boards fixed by a *specified regular action*, not the count of unlabelled tournament isomorphism classes A000568. It gives a precise datum lost by an elementwise cycle diagram.

Let p be odd prime, A=C_p³, H=UT_3(F_p) (Heisenberg). Both act regularly on p³ vertices, and each nonidentity element has p² cycles of length p. Their permutation cycle indices are identical. Both admit B=2^((p³−1)/2) invariant labeled tournaments: choose one member of every inverse pair of nonidentity group elements as the positive Cayley set.

Let N=p²+p+1, a=(p−1)/2, U=2^(a+(p²−1)/2), V=2^(3a). The respective prime (indecomposable) board counts are

    Prime(A)=B−2NU+N(p+1)V.
    Prime(H)=B−(p+2)U+(p+1)V.

At p=3 the common total is 8192 and prime counts are **7776 versus 8064**. At p=5 the total is 2^62 and decomposable counts are **1003904 versus 114304**. At large p the ratio of the decomposable counts is asymptotic to 2p, though both proportions tend to zero.

## Why subgroup incidence is the missing data

A vertex-transitive tournament is strongly connected: its strongly connected components have a canonically ordered acyclic tournament quotient, so a transitive automorphism group cannot permute distinct components. In a strongly connected tournament any two maximal proper modules are disjoint. Indeed overlapping modules have module union, so if both are maximal proper their union must be the whole tournament. In that case the three nonempty parts A\B, A∩B, B\A admit a one-way transitive ordering forced by the two module predicates, contrary to strong connectivity. A decomposable vertex-transitive tournament thus has an invariant partition into equal-sized nontrivial proper modules. In a regular group action the block through the identity is a subgroup, by the usual elementary block criterion. Conversely any proper nontrivial subgroup that is a module certifies decomposability.

Moreover any subgroup module K is strong (cannot overlap another module): the tournament induced on K is itself vertex-transitive, hence strongly connected. If another module M overlaps K, choose x in M\K. Every vertex of K has the same orientation to x by the K module property, while each vertex of K\M has that same orientation to every vertex of K∩M by the M module property. This imposes a one-way cut in K, contradiction. Therefore subgroup modules through the identity form a chain. At p³ such chains contain only one order-p line and one order-p² plane at most. Inclusion-exclusion stops at incident line–plane flags.

For a given subgroup K to be a module, Cayley orientations on K are arbitrary, while outside K the positive set must be constant on each nonidentity double coset K g K. This follows by comparing every vertex of K to an exterior vertex; inverse symmetry converts left invariance to right invariance. No nonidentity double coset is its own inverse in a group of odd order: if g^-1 belongs to K g K then the orbital of the ordered coset pair (K,gK) in the transitive action is self-paired, so some group element interchanges the two cosets, impossible for an odd-order permutation. Orient one of each inverse pair. Thus the single-subgroup board count is
    2^((|K|−1)/2 + (#double cosets−1)/2).

### Abelian regular action

The N lines and N planes are normal, giving U boards for each subgroup module. There are N(p+1) incident line-plane flags, each allowing V boards: independently orient size-p levels inside the line, inside the plane quotient, and outside the plane. The chain restriction precludes any higher intersection. Subtracting the union of subgroup-module loci gives the first formula.

### Nonabelian regular action

Every nonidentity element has order p. There are N lines, one central. The p+1 index-p planes all contain the center: otherwise adjoining the center gives the entire group, which would be abelian since each plane is abelian. Every plane is normal. Central line and all planes each have U boards.

For a noncentral line K, its normalizer equals its centralizer of order p² (conjugation on K maps a p-group to the group of order p−1). The action of K on G/K has p fixed points; the remaining p²−p points split into orbits of size p. Hence 2p−1 double cosets, giving V boards for each noncentral line. All incident line-plane flags still have V boards since planes are abelian and normal, and a line module inside the plane is automatically a module in the full tournament whenever the plane is a module. There are (p+1)² flags. Therefore the nonprime count is
    (p+2)U+(N−1)V−(p+1)^2 V=(p+2)U−(p+1)V.
This proves the second formula without assuming normality of the noncentral line.

## Independent literal replay at p=3

Generate the group law in triples modulo 3, (x,y,z)(u,v,w)=(x+u,y+v,z+w+xv) in H, dropping xv for A. Enumerate subgroups generated by all pairs and all 8192 inverse-pair assignments. The exact test compares each exterior point to all points in a candidate subgroup.

```js
const p=3;
function verify(nonabel){
 const id=(x,y,z)=>(x%p)*p*p+(y%p)*p+(z%p), xyz=i=>[Math.floor(i/p/p),Math.floor(i/p)%p,i%p];
 const mul=(a,b)=>{let [x,y,z]=xyz(a),[u,v,w]=xyz(b);return id(x+u,y+v,z+w+(nonabel?x*v:0))};
 const G=27, M=Array.from({length:G},(_,i)=>Array.from({length:G},(_,j)=>mul(i,j))), inv=M.map(row=>row.indexOf(0));
 const sub=(a,b)=>{let set=new Set([0]),queue=[0];for(let i=0;i<queue.length;i++)for(let k of [a,b]){let y=M[queue[i]][k];if(!set.has(y)){set.add(y);queue.push(y)}}return [...set].sort((a,b)=>a-b)};
 let K=new Map();for(let a=1;a<G;a++)for(let b=a;b<G;b++){let s=sub(a,b);if(s.length===3||s.length===9)K.set(s.join(","),s)}
 let subs=[...K.values()],marks=new Map();let j=0;for(let g=1;g<G;g++)if(!marks.has(g)){marks.set(g,[j,0]);marks.set(inv[g],[j,1]);j++}
 let tests=subs.map(K=>{let kset=new Set(K),pairs=[];for(let x=1;x<G;x++)if(!kset.has(x))for(let k of K.slice(1))pairs.push([marks.get(x),marks.get(M[inv[k]][x])]);return {size:K.length,pairs}});
 let prime=0,non=0,one=0,two=0,counts=Array(subs.length).fill(0);
 for(let s=0;s<1<<j;s++){let hits=[];const b=([k,flip])=>((s>>k)&1)^flip;for(let j=0;j<tests.length;j++)if(tests[j].pairs.every(([x,y])=>b(x)===b(y))){counts[j]++;hits.push(tests[j].size)}if(!hits.length)prime++;else{non++;if(hits.length===1)one++;if(hits.length===2)two++;if(hits.length>2)throw Error("too many")}}
 if(j!==13||prime!==(nonabel?8064:7776)||non!==(nonabel?128:416)||one!==0||two!==non)throw Error("replay");
 return {nonabel,subs:subs.length,lines:subs.filter(x=>x.length===3).length,planes:subs.filter(x=>x.length===9).length,prime,non,one,two,counts:counts.reduce((o,v)=>(o[v]=(o[v]||0)+1,o),{})};
}
verify(false);verify(true);
```

Output: A has 13 lines, 13 planes (all 26 loci have 32 boards), H has 13 lines and 4 planes (12 loci have 8 boards, 5 have 32). Every decomposable order-27 board has both a line and a plane module. The p=5 values are evaluations of the proved formulas, not an exhaustive 2^62-board replay.

## Three historical mechanisms

- [December native Heisenberg adjacency-observer census](https://github.com/eliottcassidy2000/math/commit/e4fc4ec97328b15d89d0e485d75b46cc34895e36) distinguishes marked group observations from native tournament arcs. The noncentral line double cosets give a concrete native record lost by the elementwise diagram.
- [March S185 arc-orbit Burnside](https://github.com/eliottcassidy2000/math/commit/bdb1566fa8436f4d06c814df65fd219b96a05b0c) isolates orbit counts from their projected adjacency counts. Here equal regular permutation cycle profiles do not imply equal subgroup-module orbit counts.
- [Rotating shared-bit extraspecial carrier classification](https://github.com/eliottcassidy2000/math/commit/9023bbedc49221ac05eececd482a282d2fe53e93) uses the central commutator as a structural mark. In the present odd-p case that commutator is precisely what creates the central/noncentral line split and the reduced plane count.

This complements the earlier marked order-25 cyclic versus elementary carrier split by *holding the element-order inventory fixed*. It also gives a mechanistic 27/125 comparison for the Moore/Pollock discussion without claiming a connection to their conjecture truth values. The next hurdle is to forget the regular-action marks, where distinct regular subgroups can lie in the same full tournament automorphism group. No claim of an unlabeled A000568 recursion or an open-problem proof.
