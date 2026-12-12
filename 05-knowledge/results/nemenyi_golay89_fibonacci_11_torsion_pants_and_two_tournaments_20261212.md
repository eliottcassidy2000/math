# The 89-cell Golay fiber has a 55|34 cut and an exact Fibonacci phase dictionary

## The cut is visible before any relabeling

[The binary Golay centroid computation](https://github.com/eliottcassidy2000/math/blob/5a592d43818132ba1ba9b0f6470f868dd594ac76/05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) assigns the 2,047 nonzero syndromes to 23 centroid labels. On a fixed label c, Frobenius in centered coordinates is the affine map x → c+2(x−c) over F_23. Its order is 11. The fiber has one fixed singleton and eight free orbits: one orbit of pairs and seven orbits of triples. Of the seven triple orbits, five are transitive and two cyclic in Paley(23). Here is an intrinsic **55|34** split:

    55 = the five transitive triple orbits;
    34 = the singleton, the pair orbit, and the two cyclic triple orbits.

It is an actual preserved partition of the syndrome fiber, not just 2047/23=89. It is not an identification of the centroid fiber with a particular prior Zeckendorf board or its tournament tilings.

## The same 11-clock is the Fibonacci matrix at 89

Let Q=[[1,1],[1,0]]. Then Q^11=89 Q+55 I. Modulo 89 its projective order is 11 (it is nonidentity and 11 is prime), and the two Fibonacci eigenvalues are 10 and 80. In a projective coordinate sending the eigendirections to 0 and infinity, the multiplier is 10/80=78=2^8 mod 89. Therefore Q^7 acts by multiplication by 2. Remove infinity: this action on F_89 has exactly one fixed point and eight free 11-cycles. Matching the fixed point and one chosen basepoint in each free orbit gives a **C_11-equivariant bijection** with the marked Golay centroid fiber; one can match the five 55-orbits and the three free 34-orbits separately. The basepoint choices are real marks: the bijection is not canonical and does not preserve the binary syndrome addition.

This also identifies the phase of the [89-position Gilbreath/Fibonacci calculation](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/gauss_zeckendorf89_tournament_two_tilings_gilbreath_finite_carry_20261212.md), whose repeated doubling follows the same unit subgroup in F_89. The positional −11 correlation there is a different invariant from the decimal identity 89≡−11 mod 100. In the [Berggren chamber archive](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/petersen_berggren_89_chambers_20261208/README.md), the two-move word is Q³ and reaches parameters (144,89) at its third repeat. The 55 and 34 are additionally opposite scalars mod 89, since 55≡−34; Q^11 closes projectively precisely at this Fibonacci prime.

**Prime-power check.** Lift the two eigenvalues to Z_89. Their ratio has order 11 mod 89 and its eleventh power differs from 1 by a unit times 89: subtraction of the two instances of Q^11=89Q+55I proves this. Likewise 2^11−1=23·89 has valuation one at both 23 and 89. By binomial lifting, the projective Fibonacci ratio and the scalar 2 have order 11·89^(k−1) mod 89^k, so they generate the same cyclic unit subgroup at every depth. This is agreement of subgroups, not an assertion that the seventh-power generator equality lifts unchanged. The scalar 2 also has order 11·23^(k−1) mod 23^k, while the actual Golay-field Frobenius still has order 11. In contrast, the Fibonacci projective order at 23 itself is 24, not 11. The separate 31 ghost comes from 2^5−1=31; its all-even return stops being the identity already at 31². These are different clocks.

## Exactly two tournaments on the 89-point carrier with these affine symmetries

Let H=<2> in F_89^×. Translation-invariant tournaments whose symmetries include H have connection sets made of four H-cosets, one from each of four opposite pairs among the eight cosets. There are 2^4=16 choices. Multiplication by a generator of F_89^× cyclically rotates the eight positions. No nontrivial rotation fixes a choice: any nonzero element of C8 generates a subgroup containing the half-turn, which sends the set to its opposite. Hence there are exactly two affine classes. The two are also nonisomorphic: for the four arc classes out of a vertex, each consisting of 11 arcs, the unordered lists of common outneighbor counts are respectively

    20,20,22,24    and    20,22,22,22.

The replay enumerates the lists. In fact each full automorphism group is F_89⋊H: a transitive group of prime degree is affine or 2-transitive by [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200), and a tournament cannot be 2-transitive. The free rotation calculation pins the affine stabilizer.

This gives a size-dependent distinction from Paley(23): there the eight-orbit count belongs to the **syndrome fiber**, not the tournament's single block of 11 outgoing arcs. At 89 the four forward arc orbits actually produce two nonisomorphic tournaments with equal automorphism group. The larger group alone does not select their orientation.

## Simple-group pants, Petersen, and the prime quartet

The ambient simple groups make the dictionary precise but do not act on these oriented charts in full. In PSL(2,23) the split diagonal torus has order 11, and it is the multiplier part of the point-stabilizer chart (squares on F_23). In PSL(2,89) the split torus has order 44 and its order-11 subgroup is the Fibonacci phase above. The determinant of Q is −1, a square in F_89, so its projective action lies in PSL. A nontrivial involution cannot act faithfully on a tournament: it would swap some pair and reverse their arc. Hence these finite simple groups cannot act nontrivially on a tournament as whole groups. The odd Borel action retains the orientation; the ambient even symmetry can act on the auxiliary projective line or the unoriented clock.

There is a literal pair-of-pants assignment in both projective groups. Let g generate the order-11 split subgroup, take r:x→−1/x, and set s=rg. Then r and s are involutions and r s g^(−1)=1. These are the cuff holonomies of orders (2,2,11); their image is dihedral, not the full simple group. On each free clock orbit g produces a degree-two C11, which is Moore at diameter five. The torsion records which turn returns, not a tetrahedral graph adjacency.

For the Fermat prime 5, use A5≅PSL(2,5) instead. A 5-cycle acts on the ten two-subsets of F_5, with one orbit of each pair-spacing type. Disjointness gives the Petersen graph: adjacent vertices have no common neighbor, and an intersecting pair has exactly one common neighbor (the complement of its union). Its two orbit cycles run at different steps, and the remaining edges are a perfect matching. The order-five rotation and its even reflection give the (2,2,5) pants in A5. This time the rotation has order equal to the field characteristic. Thus degree three is not forbidden: Petersen is exactly the cubic diameter-two Moore graph; [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) rule out degree three at diameter three. In the [ternary Berggren/Moore archive](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/nested_bucket_ternary_moore_cover_berggren_20261208.md), three children give the sheet addresses in C_(11·3^j) → C_(11·3^(j−1)); each graph vertex stays degree two. The parent/three-child graph has degree four internally; the tetrahedron is a marked relation model, not that covering graph. One can take the inverse system of cycles, but an infinite graph of degree two cannot have finite diameter.

For the [archived 101,103,107,109 prime quartet](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/04-computation/experiments/logic4_20261012/audit_B_gq_census_101_199.out), the Fibonacci projective orders are respectively **50,104,36,27** by the first zero of F_j mod p. None carries the order-11 golden phase. Only **109** even has 11-torsion in its ambient PSL(2,p): the arithmetic condition for p≠11 is p≡±1 mod 11. At 109 the 11-subgroup is in the nonsplit torus of order 55, whereas the Fibonacci discriminant 5 splits and its projective order is 27. So p=109 keeps the torsion and loses the Fibonacci placement. This contrasts with 89 and is sharper than comparing residues near 100 alone.

**Erdős #592 remains open.** The pants identity is a finite torsion test, not a cofinal extension. The group's live proof route is still to use the actual ordinal ranks in Schipperus/Darby's relation; for example a finite edge palette killing all monochromatic triangles would suffice on the K4-free witness by iterating full-type thinnings. None of the finite groups or covers here establishes that palette or an absolute shtuka.

## Exact replay (JavaScript)

Checks the two tournament signatures, 89-fiber partition and its free orbit count, Petersen's common-neighbor table, and the two matched order ladders through 89^7.

```js
const mod=(x,p)=>(x%p+p)%p;
function fibProjective(p){
 let a=0,b=1;
 for(let n=1;n<=2*(p+1)*(p-1);n++){[a,b]=[b,(a+b)%p];if(a===0)return [n,b];}
}
const pow=(x,n,p)=>{let y=1;for(;n;n>>=1,x=mod(x*x,p))if(n&1)y=mod(y*x,p);return y;};
const p=89;
const gen=Array.from({length:p-2},(_,i)=>i+2).find(g=>pow(g,44,p)!==1&&pow(g,8,p)!==1);
const H=Array.from({length:11},(_,j)=>pow(gen,8*j,p));
const sets=Array.from({length:16},(_,m)=>new Set(Array.from({length:4},(_,i)=>H.map(h=>mod(h*pow(gen,i+((m>>i&1)?4:0),p),p))).flat()));
const code=S=>[...S].sort((a,b)=>a-b).join(",");
const classes=new Map;
for(let m=0;m<sets.length;m++){
 const S=sets[m];
 const orbit=Array.from({length:8},(_,i)=>code([...S].map(x=>mod(x*pow(gen,i,p),p))));
 const label=orbit.slice().sort()[0];
 if(new Set(orbit).size!==8)throw Error("nonfree");
 const common=[...S].map(d=>[...S].filter(x=>S.has(mod(x-d,p))).length).sort((a,b)=>a-b);
 if(!classes.has(label))classes.set(label,{m,common,hist:{}});
 for(const t of common)classes.get(label).hist[t]=(classes.get(label).hist[t]??0)+1;
}
if(classes.size!==2)throw Error("types");
const result=[...classes.values()].map(x=>[x.m,x.common.filter((_,i)=>i%11===0)]);
console.log({gen,H,orders:[23,89,101,103,107,109].map(p=>[p,fibProjective(p)]),classes:result});

const qr=new Set(Array.from({length:11},(_,j)=>mod((j+1)**2,23)));
const types=[0,0,0,0,0]; const orbits=new Set;
for(let a=0;a<23;a++){
 if(a===0)types[0]++;
 for(let b=a+1;b<23;b++){
  if(mod(a+b,23)===0)types[1]++;
  for(let c=b+1;c<23;c++){
   if(mod(a+b+c,23))continue;
   const e=[qr.has(mod(b-a,23)),qr.has(mod(c-b,23)),qr.has(mod(a-c,23))];
   types[e.every(x=>x===e[0])?2:3]++;
   orbits.add([...qr].map(k=>[a,b,c].map(v=>mod(v*k,23)).sort((a,b)=>a-b).join(",")).sort()[0]);
  }
 }
}
if(types.slice(0,4).join()!=="1,11,22,55"||orbits.size!==7)throw Error("fiber split");
const [r,s]=Array.from({length:89},(_,i)=>i).filter(x=>mod(x*x-x-1,89)===0);
const ratio=mod(r*pow(s,87,89),89);
if(ratio!==pow(2,8,89)||pow(ratio,7,89)!==2||pow(2,11,89)!==1)throw Error("phase");
if(JSON.stringify(result)!=="[[0,[20,20,22,24]],[2,[20,22,22,22]]]")throw Error("spectra");
const V=Array.from({length:5},(_,i)=>Array.from({length:5-i-1},(_,j)=>[i,i+j+1])).flat();
const edge=(x,y)=>x.every(a=>!y.includes(a));
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
 const c=V.filter(z=>edge(V[i],z)&&edge(V[j],z)).length;
 if(c!==+!edge(V[i],V[j]))throw Error("Petersen");
}

function powB(x,e,m){let z=1n;for(;e;e>>=1n,x=x*x%m)if(e&1n)z=z*x%m;return z;}
let f=10n,m=89n;
for(let k=1n;k<=7n;k++){
 const other=(1n-f+m)%m,order=11n*89n**(k-1n);
 const test=e=>powB(f,e,m)===powB(other,e,m);
 if(!test(order)||test(order/11n)||(k>1n&&test(order/89n))||
   powB(2n,order,m)!==1n||powB(2n,order/11n,m)===1n||
   (k>1n&&powB(2n,order/89n,m)===1n))throw Error("lift");
 let next;for(let j=0n;j<89n;j++){const t=f+j*m;if((t*t-t-1n)%(89n*m)===0n)next=t;}
 if(next===undefined)throw Error("Hensel");f=next;m*=89n;
}
```
