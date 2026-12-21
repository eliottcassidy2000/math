# The 2,016 light K4 responses are pair torsors, but not canonically pairs

[Cauchy's symplectic calculation](https://github.com/eliottcassidy2000/math/blob/ed2df2ceb56d2e3afd01d6417422b55dcf80b462/research/cauchy-chan-pak-k4-symplectic-probe-code-and-invisible-flats.md) gives 2,016 weight-12 functions: 32 in each of 63 marked cubic cosets. This happens to equal the number of unordered pairs of the 64 labeled cores. There is an exact translation comparison, and a sharp limit on how canonical it can be. It uses the [distinction between the physical measurements and their span](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reachable-transcripts-versus-linear-cut-rank.md); no individual strong-border query is assumed to realize a selected minimum word.

Let V=F₂^6, with quadratic form q pairing the three pairs of opposite tetrahedral edges, and polar form B. Index cubic cosets by nonzero r in V, using q(x)B(r,x) modulo degree two. This r is exactly the lexicographic endpoint-pair mask: the spanning-path coefficient associated to the endpoints uses the linear variable of their opposite edge. The claim is that every weight-12 member of class r has **translation stabilizer {0,r}**, and all 32 members are a single translation orbit. For each r, the unordered pairs {x,x+r} also form one such orbit. Choosing a reference function in each class gives an equivariant bijection of these two V-sets for translations; no representative of a pair needs to be chosen. The bijection is a description of the readout span, not an identity between a light function's 12-element support and a two-element set.

## Normal form and stabilizer

Choose symplectic coordinates with B(r,x)=x0 and r the x5 direction. The representative q x0, reduced modulo degree two, is x0 Q(y), where y consists of x1,x2,x3,x4 and Q=x1 x4+x2 x3. In the two x0 slices, the polar ranks of the quadratic restrictions are among 0,2,4 and sum to at least four. The rank formula in Cauchy's argument implies the only way to achieve total weight 12 is one zero slice and one rank-four slice of weight 12. The latter is independent of x5: an x5 term, along the radical of the five-variable polar form, would balance it at weight 16. On the four-variable quotient the quadratic, with its constant determined by weight 12, is Q(y+t) for a unique t, because the polar form of Q is nondegenerate and Q itself has weight six on sixteen points. Hence the 32 functions are given precisely by the two choices of active slice and the sixteen translations of Q there.

A translation changing x0 interchanges the empty and nonempty slices, so cannot stabilize the function. On the active slice, a nonzero shift of y cannot fix a nondegenerate quadratic (its derivative would be a nonzero linear functional). This leaves precisely the x5 direction r. Orbit-stabilizer then gives the whole 32-member orbit. This proof does not need the finite census; the Gray-code replay below corroborates the stabilizer for all 63 classes.

## Why the correspondence cannot also preserve every symplectic symmetry

Consider the pair {0,r}. It is fixed by the linear symplectic stabilizer of r. If a comparison of pairs and light words were equivariant for both translations and all linear symplectic transformations, its image would be a light word fixed by this stabilizer. No such word exists, even within the same class r. In the x0=0 slice the induced symplectic action on the four-coordinate quotient is transitive on the 15 nonzero vectors and fixes zero. A six-element support in the quotient is not invariant. In the x0=1 slice, the stabilizer induces all translations of that quotient: in coordinates x=s e+t+z r with B(e,r)=1, t in the orthogonal symplectic four-space, a shear sends t to t+s u and z to z+B(u,t), fixing e up to u and fixing r; the identity can be checked by direct substitution in the alternating pairing. Hence the action is transitive there as well, which again forbids a six-element invariant support. The obstruction holds across classes because invariance of a nonzero class under the stabilizer of r forces its symplectic-dual direction to be r (the shears and the four-space symplectic group fix just the line spanned by r).

Thus the pair count has more structure than a numerical coincidence, but recovering that structure requires choosing a phase per direction. This is separate from [linear contrast costs in the physical bank](https://github.com/eliottcassidy2000/math/blob/66b03a972cc8be6b21aa2f075a523c8d64ec9ba8/research/lagrange-chan-pak-k4-affine-contrast-budget.md).

```js
const rows=(()=>{
const edges=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)edges.push([i,j]);
const pair=i=>{const [a,b]=edges[i],[c,d]=[0,1,2,3].filter(i=>i!==a&&i!==b);
const s=(...p)=>p.slice(1).reduce((v,x,j)=>v|1<<edges.findIndex(([u,w])=>Math.min(p[j],x)===u&&Math.max(p[j],x)===w),0);return [s(a,c,d,b),s(a,d,c,b)];};
function mk(mask){let a=0,b=0;for(let x=0;x<64;x++)if((x&mask)===mask){if(x<32)a|=1<<x;else b|=1<<(x-32);}return [a,b];}
const mos=Array.from({length:64},(_,i)=>mk(i)),top=edges.map((_,i)=>{const [a,b]=pair(i);return [mos[a][0]^mos[b][0],mos[a][1]^mos[b][1]]});
const pc=v=>{v=v-((v>>>1)&0x55555555);v=(v&0x33333333)+((v>>>2)&0x33333333);return ((((v+(v>>>4))&0xf0f0f0f)*0x1010101)>>>24);};
const Q=mos.filter((_,i)=>pc(i)<=2);
const ev=(a,b,x)=>((x<32?a>>>x:b>>>(x-32))&1);
const L=[];
for(let r=1;r<64;r++){
 let a=0,b=0,R=[];
 for(let j=0;j<6;j++)if(r>>j&1){a^=top[j][0];b^=top[j][1];}
 for(let i=0;i<1<<22;i++){
 if(i){const j=31-Math.clz32(i&-i);a^=Q[j][0];b^=Q[j][1];}
 if(pc(a)+pc(b)!==12)continue;
 const S=[];
 for(let h=1;h<64;h++){
  let yes=true;for(let x=0;x<64;x++)if(ev(a,b,x)!==ev(a,b,x^h)){yes=false;break}
  if(yes)S.push(h);
 }
 R.push(S.join());
 }
 L.push([r,R.length,[...new Set(R)]]);
}
return L;
})();
if(rows.length!==63||rows.some(([r,n,s])=>n!==32||String(s)!==String(r)))throw Error("stabilizer census");
console.log(rows.length,rows.reduce((v,[,n])=>v+n,0));
```
