# Where deck torsion goes when a fixed cell kills the cover

The [fixed-edge quotient](https://github.com/eliottcassidy2000/math/commit/263af8c773760b3c49d84398732faa5ce0b46826) of the sixteen-vertex core at p=9,960,169 has the same homotopy type as its source. [Hadamard](https://github.com/eliottcassidy2000/math/commit/bcd624835f463140473fa73958be80f01bed554a) and [Shannon](https://github.com/eliottcassidy2000/math/commit/930f4b9db6940cece857efa3e5db3b8150929a48) computed its degrees (1,7). The point of this follow-up is an all-group explanation of **which degree** can carry the index, plus a circular-cover model that realizes the same quotient arrow for every cyclic group.

## Gap law

Let a finite group G act cellularly on a finite connected CW complex X. Suppose a nonempty contractible fixed subcomplex F is fixed pointwise, and the remaining open cells are permuted freely (an admissible simplicial action free off F suffices). Put Y=X/G. Assume reduced integral homology vanishes below n>0 and in degrees strictly between n and n+d, with d≥1. Write M=H_n(X) and N=H_{n+d}(X). If the coinvariants N_G are torsion-free, the quotient induces

```
H_n(Y) = M_G,
H_{n+j}(Y) = H_j(G;M)                   (0<j<d),
0 → N_G → H_{n+d}(Y) → H_d(G;M) → 0.
```

The first map is the coinvariant quotient and the left arrow in the short exact sequence is induced by X→Y after passing to coinvariants. In particular when M=N=Z, with trivial action, the relative index is controlled by H_d(G;Z), not by the size of G.

**Proof.** Use the cellular chains C(X,F), degreewise free over ZG. Their coinvariants are C(Y,F); their positive homology is the reduced homology of X since F is contractible, and their degree-zero homology vanishes. The two filtrations of the double complex from a free ZG-resolution of Z give the relative form of the [Cartan–Leray spectral sequence](https://math.mit.edu/~hrm/palestine/weibel/06-group_homology_and_cohomology.pdf#page=47), E²_{a,b}=H_a(G;H_b(X,F)) converging to H_{a+b}(Y,F). The differential has bidegree (−r,r−1). Below total degree n+d only row n can contribute, and earlier rows vanish. At degree n+d the two terms are (d,n) and (0,n+d). The former cannot receive a differential from a lower nonzero row; its first possible outgoing differential would need r≥d+1 and hence negative column. The only possible incoming differential at (0,n+d) is from (d+1,n). That source is finite (finite G, finitely generated M), while N_G is torsion-free, so the differential vanishes. The filtration gives the exact sequence, and the degree-zero resolution edge is induced by the cellular quotient map. For a torsion-free middle group the Smith factors of N_G→H_{n+d}(Y) are exactly the invariant factors of H_d(G;M), padded by ones as needed.

### Consequences

* For adjacent rank-one degrees and any odd cyclic C_m, the action on Z is trivial. The first map is degree one. At the next degree, if the quotient has torsion-free homology, the map has absolute degree m because H₁(C_m;Z)=Z/m. A different placement of the factor m is impossible. When d>1 the Z/m instead appears in H_{n+1}(Y) below the upper generator, so that wider gap cannot have completely torsion-free quotient homology.
* For a perfect G the adjacent rank-one case with trivial action has no such index, since H₁(G;Z)=0. A fixed-edge quotient cannot reproduce the cyclic-seven effect just by using a seven-cycle inside a perfect group. This is a statement about the specified action on a CW complex; a nontrivial perfect permutation action on a *family* of tournaments is not an automorphism group of one fixed tournament. A nontrivial group-homology module or a longer gap is a different test.
* A regular summand ZG in M contributes nothing to H_j(G;M) for j>0. Thus it can leave one ordinary coinvariant dimension without contributing any index. The same statements hold over a field by replacing Z everywhere; in particular over F₇ the free group-algebra summands in the equivariant homology report can be separated from the remaining summands before testing the relative degree.

## The circular model and the exact tournament arrow

Let G=C_m rotate an m-fold circle cover. Add a disjoint fixed basepoint and take the n-fold reduced suspension (G acts trivially on the suspension coordinates). Off the basepoint the action is free, the quotient commutes with suspension, and both spaces are Sⁿ∨Sⁿ⁺¹ for n≥2. One can see this from the ordinary circle homology with the disjoint basepoint and the Hurewicz argument below. The quotient map on the wedge has degrees (1,m). Thus every cyclic multiplier has a literal branched suspension model, even with simply connected source and target; no cyclic fundamental group is needed after suspending.

On the tournament core the two integral complexes have no torsion, by the unit-pivot certificate below. Both are simply connected by the two triangle sweeps upstairs and the fixed-vertex lifting downstairs. H₂=0 makes them 2-connected. Represent the H₃ generator by a map S³→X. After replacing this map by a mapping cylinder the pair is 3-connected, and the relative Hurewicz theorem and homotopy long exact sequence lift the H₄ generator to a map S⁴→X. Joining these maps gives a homology equivalence, hence a homotopy equivalence by simple connectivity. The same works for Y. In these wedge coordinates the quotient map has restriction degree one on S³ and degree seven on the S⁴ projection. Any extra S⁴→S³ component can be absorbed by a triangular shear on the source wedge (the identity on S³ and the upper identity minus that S⁴→S³ component on S⁴). Consequently the **arrow**, not just its source and target, is equivalent up to chosen homotopy coordinates to the third suspension of the based-disjoint sevenfold circle cover. This is not an assertion that the unsuspended cover or the original group action is equivariantly equivalent to the tournament. The cofiber has one seven-torsion group in degree four and is the degree-seven Moore space.

In the replay, order each transitive face by its unique tournament order; all transports preserve this order. Quotient chains use orbit representatives, so projecting a face has unit coefficient, not a factor seven. For each integer boundary use column operations at ±1 pivots and then isolate that pivot by row operations. The residual for the cone is zero in every degree except the boundary from cell degree 5 to cell degree 4; there it is 7 times a matrix with a single unit Smith factor. This also locates the factor without the gap law. Source and target both have torsion-free homology, so tests of their Betti ranks in any characteristic do not locate this multiplier.

### Exact replay (JavaScript)

```js

const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const n=A.length,Q=1<<n,ok=new Uint8Array(Q),f=Array.from({length:n+1},()=>[]);
const pop=s=>{let k=0;for(;s;s&=s-1)k++;return k;};
ok[0]=1;
function order(s){const w=[];while(s){for(let z=s;z;z&=z-1){const b=z&-z,i=31-Math.clz32(b);if(((s^b)&A[i])===(s^b)){w.push(b);s^=b;break;}}}return w;}
for(let s=1;s<Q;s++)for(let t=s;t;t&=t-1){
 const b=t&-t,i=31-Math.clz32(b);
 if(ok[s^b]&&((s^b)&A[i])===(s^b)){ok[s]=1;f[pop(s)].push(s);break;}
}
const rot=s=>((s&63)<<1)|((s&64)>>6)|((s&8064)<<1)|((s&8192)>>6)|(s&49152);
const can=s=>{let v=s;for(let q=rot(s);q!==s;q=rot(q))v=Math.min(q,v);return v;};
const fq=f.map(l=>l.filter(s=>can(s)===s));
function boundary(F,canon,d){const ix=new Map(F[d-1].map((s,i)=>[s,i]));
 return F[d].map(s=>{const c=new Map();order(s).forEach((b,j)=>{const i=ix.get(canon(s^b)),v=(c.get(i)||0)+(-1)**j;if(v)c.set(i,v);else c.delete(i);});return c;});}
function unitElim(cols,num){
 const rows=Array.from({length:num},()=>new Set());
 cols.forEach((c,j)=>{for(const i of c.keys())rows[i].add(j)});
 let rk=0;
 while(true){let M=Infinity,ii=-1,jj=-1;
  scan: for(let j=0;j<cols.length;j++){
   if(!cols[j].size)continue;
   for(const [i,a] of cols[j])if(Math.abs(a)===1){
    const m=(cols[j].size-1)*(rows[i].size-1);
    if(m<M){M=m;ii=i;jj=j;if(!m)break scan;}
   }
  }
  if(jj<0)break;
  const C=cols[jj],a=C.get(ii);
  for(const j of [...rows[ii]])if(j!==jj){
   const D=cols[j],q=D.get(ii)*a;
   for(const [i,x] of C){const y=(D.get(i)||0)-q*x;if(!Number.isSafeInteger(y))throw Error('precision');
    if(y){D.set(i,y);rows[i].add(j);} else {D.delete(i);rows[i].delete(j);}
   }
  }
  for(const i of C.keys())rows[i].delete(jj);
  C.clear();rk++;
 }
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 let g=0; for(const C of cols)for(const a of C.values())g=gcd(g,a);
 if(!g)return [rk,0,0];
 if(g===1)throw Error('residual needs an additional Euclidean pivot');
 for(const C of cols)for(const [i,a] of C)C.set(i,a/g);
 const [rr,h]=unitElim(cols,num);
 if(h)throw Error('multiple residual scales');
 return [rk,g,rr];
}
const results=[];
for(const [F,canon] of [[f,s=>s],[fq,can]]) {const r=[];for(let d=2;d<=8;d++)r.push(unitElim(boundary(F,canon,d),F[d-1].length));results.push({faces:F.slice(1,9).map(a=>a.length),r});}

const cone=[];
for(let d=2;d<=9;d++){
 const J=new Map(fq[d-1].map((s,i)=>[s,i])),off=fq[d-1].length;
 const cols=boundary(fq,can,d);
 const extra=d===2?f[1].map(()=>new Map()):boundary(f,s=>s,d-1);
 extra.forEach((C,j)=>{const t=new Map([[J.get(can(f[d-1][j])),1]]);for(const [i,x] of C)t.set(off+i,-x);cols.push(t);});
 cone.push([cols.length,...unitElim(cols,off+(d===2?0:f[d-2].length))]);
}
const expect=[
 [34,4,0,0],[188,30,0,0],[626,158,0,0],[1231,468,0,0],
 [1379,762,7,1],[815,616,0,0],[220,199,0,0],[21,21,0,0]];
if(JSON.stringify(cone)!==JSON.stringify(expect)||
 results[0].r.map(t=>t.join(':')).join()!=="15:0:0,105:0:0,371:0:0,678:0:0,588:0:0,196:0:0,21:0:0"||
 results[1].r.map(t=>t.join(':')).join()!=="3:0:0,15:0:0,53:0:0,96:0:0,84:0:0,28:0:0,3:0:0")
 throw Error('integral certificate');
console.log({results,cone});
```
