# The Frobenius exception has an intrinsic deletion mark

Work on the 17-point projective line over F16; two banks (sets of points) are equivalent under PGL₂(F16). Call a class moving when fourth-power Frobenius sends it to a different projective class. The [coset census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) finds four moving classes at each size 6–11. The [uniform coset law](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) counts them without scanning subsets. Here we identify the **individual classes and their deletion edges**, which the cycle index alone does not give.

## The canonical mark and its quotient

Every moving bank has projective stabilizer of order 2. One way to infer this from the census is to use the 8,160 labeled moving banks at each size. They come in two exchanged pairs of classes. If their stabilizer orders are h₁,h₂, the orbit mass equation is 1/h₁+1/h₂=1, forcing h₁=h₂=2. The replay below verifies this independently by matrix actions.

The nonidentity element is therefore intrinsic. A characteristic-two projective involution is conjugate to τ:x↦x+1 (see [Faber, §3](https://arxiv.org/abs/1112.1999)). Its unique fixed point is ∞, so its centralizer has the form x↦x+b: an affine map commuting with τ must have slope 1. The finite τ-pairs become points of the three-dimensional F₂-space V=im(x²+x)=ker(Tr₁₆/₂), via the map x↦x²+x. The residual centralizer acts by all translations of V. This is the translation quotient case of the general quotient-map framework in [Bluher, §§3 and 8](https://arxiv.org/abs/1906.08944). Fourth power acts linearly on V. Its fixed plane is W=F₄ and the line L=im(σ−I) lies in W.

- Size 6 is a triple of distinct quotient points. Up to translation its type is exactly the 2-plane H given by their affine span's direction: all three-point subsets of one translate of H differ by translations. The moving types are the four planes H not containing L.
- Size 7 is the same triple plus the intrinsic point ∞. Toggling ∞ matches the size-6 and size-7 moving classes.
- Size 8 is four quotient points. An affine plane here is impossible for a moving bank: the translations by the inverse image of its direction would give a stabilizer of size at least eight. The remaining four-point sets are affine tetrahedra. Their sum v is nonzero and translation-invariant. For any v≠0 there are exactly eight tetrahedra of sum v: the 56 nonplanar four-sets are equidistributed by GL₃(F₂), and each translation orbit has size eight (any four-set invariant under a nonzero translation is a plane). The four moving types have v∉W.
- Complement gives the types at sizes 9, 10, 11. Before using any of these quotient tags to identify an unmarked bank, one must establish that its full stabilizer is exactly ⟨τ⟩ and that its class really moves. The finite replay explicitly checks that the four displayed quotient representatives at each size do just that, and exhaust all moving classes. The quotient alone would not rule out an accidental projectivity sending one tag to another while changing the chosen involution.

## Deleting two points: a cycle versus a complete bipartite graph

Take size 6 and size 8. In the **marked** relation require an inclusion after a projectivity that identifies both intrinsic involutions. After normalization this is inclusion of the quotient triple in the quotient tetrahedron, up to translation. In a tetrahedron with total sum v, omitting a vertex gives a triple whose missing fourth point in its affine plane is the sum of that triple. The omitted vertex differs from this missing point by v. Equivalently a triple of type H can extend to sum v precisely when v∉H.

This marked graph is C₈. Indeed, H meets W in one of the two 1-spaces of W other than L. For each such line K there are two moving H with H∩W=K; membership in them partitions V∖W into the two K-cosets. The two different choices of K give the two transverse partitions of four points into pairs. Nonmembership simply exchanges the two cosets in each partition. Their incidence graph is the subdivided square.

In the **unmarked** relation all 16 size-6/size-8 edges exist: the graph is K₄,₄. Thus eight legal induced containments necessarily change the involution when read as an inclusion. There is a further one-step contrast. From size 6 to 7 the marked graph is the perfect matching toggling the intrinsic point; the unmarked graph is K₄,₄ minus a matching. From size 7 to 8 the unmarked graph is C₈, but there are **no** marked edges: a size-8 bank omits its involution's unique fixed point and has no invariant odd subset. The unmarked 6→7→8 composition already gives all 16 edges. The complement operation reverses each of these statements on the other side of the size ladder.

This is a concrete comparison with the [archived tournament perspective ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md#tournaments-and-recursive-information): even a mark uniquely determined at *each node* need not be respected by an unmarked size-transfer edge. Counting unmarked neighbors, counting marked neighbors, and multiplying one-point incidence matrices are three different measurements. These banks are projective configurations in characteristic two, not tournaments; the result is a test for the deletion dictionary, not a theorem about all tournament decks or an absolute shtuka.

## Transfer: a Sylow-point bijection at every characteristic

Let K be a finite field of characteristic p and let m be any positive multiple of p with m+1≤|P¹(K)|. On both the size-m and size-(m+1) layers consider the projective classes whose stabilizer order is divisible by p. These two slices are Galois-equivariantly bijective, preserving the Sylow p-order, whether maximal allowed by m or smaller. Choose a Sylow p-subgroup of the bank stabilizer and toggle its unique fixed point. The point may not be canonical in a labeled bank, but the resulting projective class is.

In fact the translations form a Sylow p-subgroup of PGL₂(K), of order |K|. Every nontrivial p-subgroup is therefore conjugate to translations, fixes exactly one point, and acts freely off it. On the zero-residue side (size m≡0 mod p) any nontrivial p-subgroup fixing the bank must have its fixed point outside the bank; on size m+1 the point must be inside. On either side its order divides m. Toggling the point retains the chosen subgroup U. If U were not Sylow in the new stabilizer, a larger p-subgroup T containing U would fix the same unique point (any T-fixed point is U-fixed) and so would stabilize the original bank as well. This contradicts U being Sylow there. Sylow conjugacy, applied in each stabilizer, proves that the induced projective class is independent of that choice and that the two toggles are inverse. The same proof works for any field automorphism because it carries stabilizers, Sylow subgroups, and their unique fixed points to their counterparts. The theorem is first about classes. When σ has p-power order, it also preserves whether a σ-stable class admits a σ-fixed chart. Indeed, existence of a chart is equivalent to a semilinear stabilizer containing a lift conjugate to σ. Such a lift has p-power order and lies in a Sylow p-subgroup of the semilinear stabilizer (inside PGL₂(K)⋊⟨σ⟩). Its intersection with the normal projective stabilizer is a Sylow p-subgroup there. Thus the lift preserves the unique fixed point of that projective subgroup, and it still stabilizes the toggled bank. The inverse direction is the same. This does not assert that either bank has a fixed chart. Compare the independent [nonsplit fixed-class chart obstruction](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md).

In characteristic two every four-set has a Klein-four stabilizer subgroup: the identity and three double transpositions preserve its cross ratio and hence are induced by projectivities. The size bound makes this subgroup Sylow. Thus every four-set class corresponds to one five-set class with stabilizer order divisible by 4, and this correspondence preserves Frobenius orbit lengths. In particular the [uniform quadratic-Frobenius count of exchanged four-set pairs](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md) is exactly the count of exchanged five-set pairs **in this Sylow-four slice**. Over F64 this gives three such five-set pairs; it is not a claim about the other five-sets. For quadratic Frobenius in even characteristic, the point toggle therefore also pairs all chart-obstructed classes between sizes 4j and 4j+1: a non-descending class can only have the [translated Frobenius lift](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md), whose square gives a nonidentity projective involution. The same argument recovers our 6→7 matching over F16 with Sylow order 2. It does not give an estimate for the dense unrestricted banks covered by the [entropy law](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md).

## Exact replay

Use F₂[t]/(t⁴+t+1) with coefficients packed into integer bit masks and ∞ labeled 16. The code normalizes one nonzero matrix entry to 1, enumerates each of the 4,080 projectivities exactly once, and scans each orbit once using its least bit mask. Matrix rows below are targets, columns sources. The script uses no external libraries.

```js
const F=16,N=17,all=(1<<N)-1;
function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=19;}return r}
function pw(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r}
const X=[...Array(N).keys()],f=X.map(x=>x===F?x:pw(x,4)), perms=[];
for(let a=0;a<F;a++)for(let b=0;b<F;b++)for(let c=0;c<F;c++)for(let d=0;d<F;d++){
 if(mul(a,d)===mul(b,c))continue;
 if([a,b,c,d].find(x=>x)!==1)continue;
 perms.push(X.map(x=>{let [u,v]=x===F?[a,c]:[mul(a,x)^b,mul(c,x)^d];return v?mul(u,pw(v,14)):F;}));
}
if(perms.length!==4080)throw Error("group");
function act(m,p){let r=0;while(m){let b=m&-m;m^=b;r|=1<<p[31-Math.clz32(b)];}return r}
let C=new Int32Array(all+1).fill(-1),S=new Map();
for(let i=0;i<=all;i++)if(C[i]===-1){let h=0;for(let p of perms){let j=act(i,p);C[j]=i;if(j===i)h++;} S.set(i,h);}
const h=x=>mul(x,x)^x,V=[...new Set(X.slice(0,F).map(h))].sort((a,b)=>a-b),P=[],T=[],mask=Q=>X.slice(0,F).reduce((m,x)=>m|(Q.includes(h(x))?1<<x:0),0),tag=(Q)=>Q.reduce((a,b)=>a^b,0);
for (let i=1;i<V.length;i++)for(let j=i+1;j<V.length;j++){
 let u=V[i],v=V[j],H=[0,u,v,u^v].sort((a,b)=>a-b);
 if(P.some(r=>String(r.H)===String(H)))continue;
 P.push({H,m:mask([0,u,v])});
}
for(let v of V.filter(x=>f[x]!==x)){
 let Q; outer:for(let a of V.slice(1))for(let b of V.slice(1))for(let c of V.slice(1)){
   if(new Set([0,a,b,c]).size===4 && (a^b^c)===v){Q=[0,a,b,c];break outer;}
 }
 T.push({v,Q,m:mask(Q)});
}
const moving=m=>C[m]!==C[act(m,f)], PP=P.filter(r=>String(r.H.map(x=>f[x]).sort((a,b)=>a-b))!==String(r.H));
const rows=[PP.map(r=>r.m),PP.map(r=>r.m|(1<<F)),T.map(r=>r.m)];
const allMoves={};for(let [m,st] of S)if(moving(m)){
 let size=X.filter(x=>m>>x&1).length;
 (allMoves[size]??=[]).push(st);
}
const contain=(a,b)=>{const outs=new Set();for(let i=b;;i=(i-1)&b){if(X.filter(x=>i>>x&1).length===X.filter(x=>a[0]>>x&1).length)outs.add(C[i]);if(i===0)break;}return a.map(m=>+outs.has(C[m]));};
const [six,seven,eight]=rows;
const result={V,planes:PP,tets:T,allMoves,tagdata:rows.map(r=>r.map(m=>[C[m],C[act(m,f)],S.get(C[m])])),sixSeven:seven.map(m=>contain(six,m)),sevenEight:eight.map(m=>contain(seven,m)),unmarked:eight.map(m=>contain(six,m)),marked:T.map(r=>PP.map(p=>+(!p.H.includes(r.v))))};
for(let [size,ss] of Object.entries(allMoves))if(+size<6||+size>11||ss.length!==4||ss.some(x=>x!==2))throw Error("movers");
for(let r of rows)if(r.length!==4||new Set(r.map(m=>C[m])).size!==4||r.some(m=>!moving(m)))throw Error("tags");
const rowsOf=M=>M.map(r=>r.join("")).join("/");
const target={sixSeven:"1101/0111/1110/1011",sevenEight:"1010/0101/0011/1100",
unmarked:"1111/1111/1111/1111",marked:"0011/1100/0101/1010"};
for (const k in target) if (rowsOf(result[k])!==target[k]) throw Error(k);
if (Object.keys(allMoves).length!==6) throw Error("missing size");
console.log(JSON.stringify(result));
```
