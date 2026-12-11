# Exact stationary repeated-return Smith factors, all bands at odd primes

This gives explicit input/output basis comparisons extending Heraclitus's initial two coefficient bands and Lagrange's compression to binomial return blocks. [Euclid independently proved the same Smith list at every prime and width](https://github.com/eliottcassidy2000/math/commit/8f537a69b015e766ddb50f9e9333f8b23a1b3dc2) via indices. The integral block operations below give a second proof in the stated ranges. The final section uses Euclid’s general index formula to compute the actual obstruction in the natural, nonsplit sequence, at *all* primes and widths. Write v=d−1 and k=v_p(L). The free constant in Z_p[T]/((T−1)^d,T^L−1) splits as before. Its torsion is the Smith list S_k(v) obtained from multiplication by g_k=((1+x)^(p^k)−1)/x on Z_p[x]/x^v, discarding unit (exponent zero) factors. Put S_0(v)=empty, e_k=(p−1)p^(k−1), D_k=p^k−1.

For **every odd p and every v,k** the exact recursion is:
- If v<e_k, pad S_(k−1)(v) to v entries with zeros and add 1 to every entry.
- If v≥e_k, take S_(k−1)(v) with 1 added to every entry and adjoin the e_k uniformizer factors of the exponent v−D_(k−1). Namely, with t e_k+r=v−D_(k−1), 0≤r<e_k, adjoin e_k−r copies of t and r copies of t+1, and discard zeros.

The second formula holds for p=2 whenever v≥3e_k, and the first reduction is valid at 2 wherever its smaller problem is known. The unrestricted dyadic transition is only numerical here. For p=3,k=2, the old example v=8 has exponents (1,1,1,1,1,1,5,5); at v=9, the next coefficient band has (1,1,1,1,1,2,5,6). The calculation uses integral gluing, not merely the determinant or the rational cyclotomic factors.

## Integral comparison

Let O=Z_p[ζ_(p^k)], π=ζ_(p^k)−1, so π is a uniformizer of degree e=e_k. Let A=Z_p[x]/g_(k−1) and L=Z_p[x]/g_k. Their x^v cokernels agree with the truncated multiplication formulation by taking the same two generator ideal (g,x^v). In the range v<e, the Eisenstein factor f=Φ_(p^k)(1+x)=p times a unit modulo x^v, proving the first rule at all primes. At k=1 directly use O.

For k≥2, f≡p modulo g_(k−1), because (1+x)^(p^(k−1))=1 modulo g_(k−1). The two polynomial ideals intersect in the product. Their common quotient is R=A/pA=F_p[x]/x^D where D=D_(k−1)<e; equivalently R=O/π^D O because g_(k−1)(π) has valuation D, as also follows from the cyclotomic augmentation congruences in [Lee's paper](https://doi.org/10.5831/HMJ.2015.37.2.265). Therefore L is the pullback A×_R O. Choose Z_p-linear lifts S:O→A and S':A→O of the corresponding residue maps. Write M=x^v on A, N=π^(v−D) on O, R'=π^(−D)S'. Use the coordinates (p a+S z,z) on the input L and (a',S'a'+π^D z') on the output. The operator x^v has exact matrix
```
    [[pM, YN], [−R'pM, WN]],  Y=M S N⁻¹,  W=I−R'Y.
```
S respects the residue mod π^D, so S(π^a O)⊂p^h A when a=h e+r (0≤r<e), with one extra p if r≥D. This holds for negative a as a rational map by p-scaling.

Suppose M is divisible by p^b, and write v=q e+r (this q is a quotient, not another prime). Then b≥q+1 gives Y integral and divisible by p: applying the preceding bound at a=D−v gives S(π^(D−v)O)⊂p^(−q)A. Further,
```
    YR' = M S π^(−v) S'
```
is divisible by p as soon as b≥q+1 if r≤e−D, or b≥q+2 otherwise. Also pR' is integral. Thus W is integral and invertible by the determinant identity det(I−R'Y)=det(I−YR'). The upper-right block may be eliminated by subtracting YW⁻¹ times the second row. The new upper-left block is (I−YR')⁻¹ pM, equivalent to pM. Finally the lower-left block may be eliminated by a column operation since N⁻¹W⁻¹R'pM is integral: R'pM maps into p^b O, and e b≥v−D. This proves the desired split into pM and N by integral bases.

## Induction checks the split threshold

At the previous level the least Smith valuation in the rank-D_(k−1) lattice is b=floor((v−D_(k−2))/e_(k−1)) whenever the second rule applies there. Indeed the uniformizer block has this least value; deeper blocks have one more p and greater slope, so none is lower. Explicitly, if a deeper degree is e' and lower offset D'<e', then 1+floor((v−D')/e')>(v/e')−1≥v/(p e') for v≥p e'. This also covers the first (one-field) base step.

For odd p and v≥e, put e'=e_(k−1), D'=D_(k−2). Then e=p e' and b≥p q−1≥q+1. In the case r>e−D we have r−D'≥e' (use D=p^(k−1)−1, D'=p^(k−2)−1), so b≥p q+1≥q+2. The previous level is already in its splitting range since v≥e. At p=2 and v≥3e, the same induction gives b≥2q−1≥q+2; its previous level is also already stable. This finishes the claimed ranges. As an extra check, total torsion exponent sum is kv, the valuation of the original determinant.

## The canonical seam is always nonsplit, and has an exact obstruction at every depth

Despite the Smith list separation, the natural projection dropping the highest cyclotomic layer never splits as a finite Z_p-module at positive width (k≥2, v≥1). To see what is being glued, write M_j=A_j/x^vA_j. Multiplication by x^v is injective on the rational cyclotomic lattices. The exact pullback sequence for A_k, followed by the snake lemma, gives the canonical exact sequence
```
    0 → O/π^v O → M_k → M_(k−1) → 0,
```
using the kernel π^D O of the lower projection. Its connecting map for multiplication by p^s is
```
    ∂_s : M_(k−1)[p^s] → O/(π^v,p^s).
```
Here is a literal seam readout. If a represents a parent class and p^s a=x^v u, choose lifts z_a,z_u∈O of a,u in the common ring R. Then
```
    ∂_s(a) = (p^s z_a − π^v z_u)/π^D mod (π^v,p^s).
```
The numerator lies in π^D O because the residues agree, and the formula is independent of the representative and lifts by the exact sequence (or by changing them explicitly).

Let b_s be the number of lower Smith factors of exponent ≥s. The image length of this connecting map over F_p (that is, log_p of its size, not a claim that the group is elementary) is exactly
```
    ℓ_s = b_s − min(D, max(0,v−s e)).
```
Since ∂_s commutes with x and Z_p, its image is the unique O-ideal of this length in O/(π^v,p^s), namely the ideal generated by π^(min(v,se)−ℓ_s). Proof: let J_k(s) be Euclid’s integrality index for x^v at level p^s. The length of M_k[p^s] is sD_k−J_k(s). Exactness makes ℓ_s the sum of the lengths of the left and right p^s-kernels minus the middle length. Using J_k(s)=J_(k−1)(s−1)+(se−v+D)_+ gives the displayed formula after noting J_(k−1)(s)−J_(k−1)(s−1)=D−b_s.

At s=ceil(v/e) the subtracted term vanishes. The lower ring has a quotient from the first cyclotomic layer, whose largest Smith exponent is ceil(v/(p−1))≥s. Thus ℓ_s=b_s>0 and the natural extension never splits. Nevertheless the first p-kernel can look split. At p=3,k=2,v=9, ∂_1=0 while ∂_2 has image of length 2. In this sense the repeated-prime seam is truly invisible to the first read and recovered at the second.

## Modular replay

This exact elimination checked 1,403 small cases, including dyadic transition cases where the displayed conjectural continuation happens to work but is not justified here.
```js
function sm(p0,k,v){const p=BigInt(p0),prec=k+v+4,M=p**BigInt(prec),N=p**BigInt(k);
 const mod=x=>(x%M+M)%M;
 const val=x=>{if(!x)return prec;let a=0;while(!(x%p)){x/=p;a++;}return a;};
 function inv(a,m){let u=a,v=m,b=1n,c=0n;while(v){let s=u/v;[u,v]=[v,u-s*v];[b,c]=[c,b-s*c];}return (b%m+m)%m;}
 let g=[],z=1n;for(let j=1;j<=v;j++){z=z*(N-BigInt(j-1))/BigInt(j);g.push(mod(z));}
 let A=Array.from({length:v},(_,i)=>Array.from({length:v},(_,j)=>i>=j?g[i-j]:0n)),got=[];
 for(let t=0;t<v;t++){let a=prec,i=t,j=t;for(let s=t;s<v;s++)for(let w=t;w<v;w++)if(val(A[s][w])<a){a=val(A[s][w]);i=s;j=w;}
 [A[t],A[i]]=[A[i],A[t]];for(let s=0;s<v;s++)[A[s][t],A[s][j]]=[A[s][j],A[s][t]];
 const f=p**BigInt(a),h=inv(A[t][t]/f,M/f);got.push(a);
 for(let s=t+1;s<v;s++){let u=(A[s][t]/f*h)%(M/f);for(let w=t;w<v;w++)A[s][w]=mod(A[s][w]-u*A[t][w]);}}
 return got.filter(a=>a);
}
function fast(p,k,v){if(k===0||v===0)return [];const e=(p-1)*p**(k-1),D=p**(k-1)-1;if(v<e){const a=fast(p,k-1,v).map(n=>n+1);return [...Array(v-a.length).fill(1),...a];}
let b=fast(p,k-1,v).map(n=>n+1);const q=Math.floor((v-D)/e),r=(v-D)%e;return [...Array(e-r).fill(q),...Array(r).fill(q+1),...b].filter(Boolean).sort((x,y)=>x-y);}
let n=0;
for(const [p,kMax,vMax] of [[2,5,80],[3,4,82],[5,3,75],[7,2,65]])
 for(let k=0;k<=kMax;k++)for(let v=0;v<=vMax;v++){
  if(fast(p,k,v).join()!==sm(p,k,v).join())throw Error([p,k,v]);n++;
 }
if(n!==1403)throw Error("case count");
```
