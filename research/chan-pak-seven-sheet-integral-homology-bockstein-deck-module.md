# Integral and characteristic-seven reads of the seven-sheet Chan–Pak flags

Stimulus: the [seven-sheet flag-cover computation](https://github.com/eliottcassidy2000/math/blob/9b5442a910a6845a85569ccfa3287456c120bdd0/research/hardy_chanpak_two_rotation_flag_seven_sheet_quotients_20261213.md) finds seven simply connected bare flags and one flag with fundamental group Z. Here are their integral homology, a mod-seven cup-product obstruction, and the deck action on the cover. Scope: the same eight bare cores, plus the indicated 15-vertex check, not all rotational witnesses.

## Integral replay and cover homotopy type

Orient a transitive face by its unique directed order. A rotation preserves that order, so the quotient cellular chain groups have one integral basis element per orbit of faces, with boundary obtained by deleting vertices and retaining the alternating signs, then taking the orbit representative. Over the integers, cancel a boundary entry ±1 by row/column operations and remove its acyclic generator pair. The replay gives:

| Bare covers | Cover, positive-degree integral homology | Quotient, positive-degree integral homology |
|---|---|---|
| Six simply connected classes with mod-two b₃=8 | H₃=Z⁸ | H₁=Z/7, H₃=Z² |
| Class at p=2,163,467 | H₃=Z | H₁=Z/7, H₃=Z |
| Class at p=3,550,843 | H₁=Z | H₁=Z |

All unlisted positive degrees vanish. In the first two rows the quotient residual boundary is literally a single entry ±7 from degree two to degree one; the last quotient instead has a primitive column (-3,2). The mod-two counts miss the seven-torsion because 7 is invertible modulo two. The fixed-vertex core at 9,777,541 has free integral homology Z⁸, Z², Z in degrees two, three, four; that rotation is not a free cover.

The seven simply connected covers are actually homotopy equivalent to bouquets of three-spheres (eight or one). Integral H₂ vanishes, so Hurewicz gives π₂=0 and identifies π₃ with H₃. Realize an integral basis by spheres and apply the homological Whitehead theorem to that map of simply connected CW complexes. For the exceptional pair we use only the π₁ and H₁ statements; ordinary chain reduction does not determine its homotopy type.

## A lens-type read that the Betti numbers alone cannot give

For any of the seven simply connected covers, its quotient Q has π₁=C₇ and π₂=0. Therefore a classifying space BC₇ can be built from Q by attaching cells in dimensions at least four to kill all the remaining higher homotopy. Restriction from BC₇ to Q is an isomorphism on cohomology through degree two and injective in degree three. Write u for the degree-one generator with F₇ coefficients. The cyclic-group cohomology ring is `Λ(u) ⊗ F₇[βu]`, where β is the mod-seven Bockstein. In Q both **βu and u·βu are nonzero** by naturality and the indicated isomorphism/injection. This is stronger than seeing the seventh torsion or the Betti table. For example, the Moore complex obtained by attaching a 2-cell by degree seven to a circle, wedged with one or two 3-spheres, has the same homology as the corresponding Q, but its degree-one class times its Bockstein is zero: both come from the two-dimensional wedge summand. No homeomorphism to a lens manifold or full quotient homotopy classification is claimed.

## Rational and modular deck action

At every nonidentity deck translation the alternating chain trace vanishes, since permutation of the free oriented-face orbits fixes no face. With only H₀ and H₃ on the cover, the trace on H₃ is consequently 1 at every nonidentity translation. The rational deck module is thus the trivial module plus `(b₃−1)/7` copies of the regular module.

There is an exact analogue in characteristic seven, despite nonsemisimplicity. Write `k=F₇`, `R=k[C₇]=k[e]/(e^7)` with `e=g−1`. The oriented cellular chains are free R-modules. The free acyclic portion above degree three splits off: at the top, the differential injects a free (hence injective) module, since R is Frobenius, and one works downwards. One sees self-injectivity directly from the perfect pairing given by the coefficient of `e^6` in a product, identifying R with its linear dual. The remaining complex is a length-four free resolution of the trivial module k except for the degree-three kernel H₃. In the periodic resolution of k, the maps alternate multiplication by `e` and `e^6`, and the fourth syzygy is k. Schanuel comparison of the two truncated resolutions shows that H₃ is stably k. Jordan blocks of lengths 1 through 7 are the indecomposables over R, and adding free modules only adds blocks of size seven. Thus H₃ over F₇ is **one block of length one and `(b₃−1)/7` blocks of length seven**. The six rank-eight covers really do carry a full seven-step deck block; the rank-one cover does not. This mod-seven tower is different from the perfect nonabelian horn-word transport.

## FINITE-EXACT chain replay

Here a,b are the three-bit masks for the internal winning difference choices and s is the seven-bit mask for cross-bank winning differences. k=1 adds the first distinguishing fixed vertex. The code checks the complete residual chain groups and all nonzero matrix entries without numerical rank estimates.

```js
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
function matrix(a,b,s,k){
 const n=k?15:14;
 return Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>{
   if(x===y)return 0;
   if(x===14)return +(y>=7); if(y===14)return +(x<7);
   if((x<7)===(y<7))return +A[x<7?a:b].includes((y-x+7)%7);
   if(x<7)return +!!(s>>((y-x)%7)&1);
   return +!(s>>((x-y)%7)&1);
 }));
}
function faces(A){
 const n=A.length,F=Array.from({length:n},()=>[]);
 for(let s=1;s<1<<n;s++){
  const V=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
  if(new Set(V.map(v=>V.reduce((r,w)=>r+A[v][w],0))).size===V.length)F[V.length-1].push(s);
 }
 return F;
}
const boards=[[2158693,0,1,9,0],[2158693,0,1,55,0],[2163467,3,3,3,0],
[3513421,0,3,7,0],[3513421,0,3,15,0],[3520009,0,4,19,0],
[3520009,0,4,27,0],[3550843,0,0,7,0],[9777541,0,0,1,1]];
function chain(A,quo){
const F=faces(A);while(F.length&&!F.at(-1).length)F.pop();
const orbit=s=>{if(!quo)return s;let z=s;for(let j=1;j<7;j++){let w=0;for(let x=0;x<14;x++)if(s>>x&1)w|=1<<((x<7?0:7)+(x%7+j)%7);z=Math.min(z,w);}return z;};
const F0=F.map(a=>a.filter(s=>orbit(s)===s));const D=[];
for(let k=0;k<F.length;k++){
 const R=k?new Map(F0[k-1].map((s,i)=>[s,i])):null;
 const a=Array.from({length:R?.size??0},()=>Array(F0[k].length).fill(0));
 if(k)F0[k].forEach((s,j)=>{
 const ord=Array.from({length:A.length},(_,x)=>x).filter(x=>s>>x&1).sort((x,y)=>A[x][y]?-1:1);
 ord.forEach((v,i)=>a[R.get(orbit(s^(1<<v)))][j]+=i%2?-1:1);});
 D.push(a);
}
return [F0.map(a=>a.length),D];
}
function cancel(C,D){
 for(let k=1;k<C.length;k++)for(;;){
 let x=D[k].findIndex(r=>r.some(v=>Math.abs(v)===1));if(x<0)break;
 let y=D[k][x].findIndex(v=>Math.abs(v)===1),s=D[k][x][y];
 for(let i=0;i<C[k-1];i++)if(i!==x&&D[k][i][y]){
 let p=s*D[k][i][y];for(let j=0;j<C[k];j++)if(j!==y)D[k][i][j]-=p*D[k][x][j];}
 D[k].splice(x,1);D[k].forEach(r=>r.splice(y,1));
 if(k>=2)D[k-1].forEach(r=>r.splice(x,1));if(k+1<C.length)D[k+1].splice(y,1);
 C[k-1]--;C[k]--;
 }return [C,D.map(M=>M.map(r=>r.map(x=>x===0?0:x)))];
}

for(const [p,a,b,s,k] of boards){
 const T=matrix(a,b,s,k), [C,D]=cancel(...chain(T,false));
 const last=p===3550843, small=p===2163467;
 const trimmed=x=>{const y=x.slice();while(y.at(-1)===0)y.pop();return y.join();};
 const coeff=x=>x.flat(2).filter(Boolean).sort((a,b)=>a-b);
 if(trimmed(C)!==(k?"1,0,8,2,1":last?"1,1":small?"1,0,0,1":"1,0,0,8")||coeff(D).length)throw Error("cover");
 if(k)continue;
 const [B,E]=cancel(...chain(T,true)), w=coeff(E);
 if(trimmed(B)!==(last?"1,2,1":small?"1,1,1,1":"1,1,1,2"))throw Error("quotient");
 if(last?w.join()!=="-3,2":w.length!==1||Math.abs(w[0])!==7)throw Error("residual boundary");
}
```
