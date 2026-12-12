# The fixed-path tiling quotient has a two-step memory defect of rank at least A000568(n−4)

**Result.** Keep the Hamiltonian path fixed and flip one uniformly chosen free arc at each step. The weighted unlabeled mutation graph has the correct one-step stationary transitions, but its square is not the true two-step transition matrix for any n≥4, even starting at stationarity. With m=binom(n−1,2), the two-step defect has at least A000568(n−4) eigenvalues at least 2/(5m²) in the stationary inner product. The quotient is exact for n=3. This is distinct from flipping any of the binom(n,2) arcs, which does commute with relabeling and is lumpable.

## An exact matrix dictionary

Read the March [fixed-path tiling cube archive](https://github.com/eliottcassidy2000/math/blob/11c1e532aa08a2af2b402c5028c65aff14a66364/07-reflections/the-tiling-hypercube.md) as defining a compressed chain. A bit records a free arc, the base path 0→1→…→n−1 is fixed, and the cube walk W=A/m is symmetric. The isomorphism fibers define the orthogonal projection P by uniform averaging over a fiber, using the uniform measure on the labeled cube. Then K=PWP on the range of P is the reversible weighted class graph. In contrast L=PW²P is the actual two-step conditional class law starting in a uniformly chosen representative of the initial class; this is also the ordinary stationary conditional law. The exact difference is

    D = L − K² = PW(I−P)WP = ((I−P)WP)* ((I−P)WP).

In particular D is positive semidefinite, and vanishes precisely when the fiber-constant subspace is invariant under W, the [Kemeny–Snell row-sum criterion for lumpability](https://math.pku.edu.cn/teachers/yaoy/Fall2011/Kemeny-Snell_Chapter6.3-4.pdf#page=2). For a class C, write N_C(x) for its neighbor count from x. The diagonal has an especially simple interpretation:
    D(C,C) = Var(N_C(x) | x∈C)/m²
only when the variance is restricted to that same source class and the other source contributions vanish; in general D(C,C) is the sum of the corresponding variances over *all* source classes, weighted by their relative sizes to C. Thus the same-class variance always supplies a lower bound, not generally equality. Equivalently, the square of the compressed adjacency inserts an artificial uniform re-choice of the intermediate tiling. The actual chain does not make that choice.

## The four-vertex carrier

Order the three free bits by (0,2),(0,3),(1,3), first bit least significant, and use 1 for reversal. The unique strong four-vertex tournament B has five tilings: 2,3,5,6,7. This follows either by direct classification, or by observing that those five and only those five have a backward edge crossing each cut of the fixed path, giving strong connectivity. Their internal neighbor counts into the same set are respectively 2,2,1,2,3. The mean is 2 and the variance is 2/5. For n=3 the two cube vertices belong to different classes, so no information is lost.

## One independent contrast for every possible suffix

For every unlabeled tournament S on n−4 vertices take C_S=B⊕S, all cross-arcs pointing from B to S. These are distinct classes: the first strong component is exactly B, and the remainder is S. Every Hamilton path in C_S traverses B first and then S, so the tiling fiber is the Cartesian product of the five B tilings with the S fiber. Use C_S also as an observation card, and write f=Σ_T a_T 1_{C_T}.

On the source fiber C_S, condition on its suffix tiling. A prefix flip can produce a card C_T only if B stays strong, in which case T=S. A cross flip merges B and at least one suffix vertex into its strong component: the flipped arc returns to B, the other forward arcs still permit a return from B to that suffix vertex, and the original B remains strongly connected. So no cross flip contributes. A suffix flip's contribution depends only on the fixed suffix and not on the B tiling. Therefore

    Var(Af | C_S, fixed suffix) = (2/5) a_S².

All other source fibers contribute nonnegative variance. By conditional variance and the identity for D,

    ⟨f,Df⟩ ≥ 2/(5m²) Σ_S Pr(C_S) a_S² = 2/(5m²) ||f||².

The min–max principle gives the eigenvalue and rank bound. This uses every suffix, including arbitrary decomposable ones, not a family with a prescribed score sequence. If comparing directly in class coordinates, the inner product weights each class by its Hamiltonian-path fiber size. No nonzero-spectrum claim is made for a different Hamilton path reversal operator or for an unmarked absolute shtuka.

## Replay

Exhaustive literal canonicalization checks the 1,098 tilings for n=3,4,5,6; the numbers of ordered (source, target) fiber pairs with nonconstant one-step counts are 0,4,48,559. The carrier replay also verifies 15 conditional within-fiber difference identities. The general lower bound uses the exact prefix/suffix factorization rather than a numerical eigenvalue computation.

```js
function test(n){
 const edges=[],free=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j>i+1)free.push(edges.length);edges.push([i,j]);}
 const perms=[];function rec(a,u){if(a.length===n){perms.push(a);return;}for(let i=0;i<n;i++)if(!(u>>i&1))rec([...a,i],u|1<<i);}rec([],0);
 const idx=Array.from({length:n},()=>[]);edges.forEach(([i,j],k)=>idx[i][j]=idx[j][i]=k);
 const maps=perms.map(p=>edges.map(([i,j])=>[idx[p[i]][p[j]],Number(p[i]>p[j])]));
 const N=1<<free.length, classes=[],enc=[],buckets=new Map();
 for(let x=0;x<N;x++){
  let z=0;free.forEach((j,i)=>{if(x>>i&1)z|=1<<j;});enc.push(z);
  let y=Infinity;for(const m of maps){let w=0;m.forEach(([j,r],i)=>w|=((z>>j&1)^r)<<i);if(w<y)y=w;}classes.push(y);
  if(!buckets.has(y))buckets.set(y,[]);buckets.get(y).push(x);
 }
 const hits=classes.map((_,x)=>{const m=new Map();free.forEach((j,i)=>{const c=classes[x^(1<<i)];m.set(c,(m.get(c)||0)+1);});return m;});
 function strong(x){const z=enc[x];for(let cut=1;cut<n;cut++){let cross=false;edges.forEach(([i,j],k)=>{if(i<cut&&j>=cut&&(z>>k&1))cross=true;});if(!cross)return false;}return true;}
 const bad=[];let rankRows=[];
 for(const [c,B] of buckets)for(const [b,T] of buckets){const v=B.map(x=>hits[x].get(b)||0);
 if(new Set(v).size>1)bad.push({c,b,B,T,v,strong:[strong(B[0]),strong(T[0])]});}
 return {n,cubes:N,buckets:[...buckets],bad,free:free.map(i=>edges[i]),classes,hits};
}
const A=[2,3,5,6,7];
let boards=0,diagnostic=0;
for(let n=3;n<=6;n++){
 const t=test(n);boards+=t.cubes;
 if(t.bad.length!==[0,4,48,559][n-3])throw Error('bad ordered pairs');
 if(n<4)continue;
 const prefix=t.free.map(([i,j],k)=>j<4?k:-1).filter(i=>i>=0);
 const suffix=t.free.map(([i,j],k)=>i>=4?k:-1).filter(i=>i>=0);
 const remap=(x,I)=>I.reduce((s,k,i)=>s|((x>>i&1)<<k),0);
 const expected=[2,2,1,2,3],C=new Set();
 for(let b=0;b<2**suffix.length;b++)C.add(t.classes[remap(2,prefix)|remap(b,suffix)]);
 for(let b=0;b<2**suffix.length;b++){
  const x=A.map(a=>remap(a,prefix)|remap(b,suffix)),c=t.classes[x[0]];
  for(const k of C)for(let i=0;i<x.length;i++){
   if(t.classes[x[i]]!==c)throw Error('prefix fiber');
   const delta=(t.hits[x[i]].get(k)||0)-(t.hits[x[0]].get(k)||0);
   if(delta!==(k===c?expected[i]-expected[0]:0))throw Error('conditional covariance');
   diagnostic++;
  }
 }
}
console.log({boards,diagnostic});
```
