# The binary cubic norm graph is a symmetrized Singer graph

[Erdős’s oriented local classification](https://github.com/eliottcassidy2000/math/blob/1e966d7467a3ea1e88d7c234567387285d7d4440/05-knowledge/results/binary_cubic_norm_neighborhood_spectrum_erdos_20261211.md) asks for a global character bridge. The two orientations in the neighborhood of 1 are precisely a planar Singer difference set and its inverse. This gives a uniform spectrum bound, diameter two, and an exact trace rule for every pair's common neighbors. The construction is an undirected graph on the norm class; it is not the affine read-lattice Smith quotient.

Put Q=2^m, K=F_(Q³), E=F_Q, H=ker N_(K/E), and join x,y∈H when x+y∈H. Write A={a∈H : a^(Q+1)+a+1=0}. The following hold for every m:

- The connection set is S=A∪A⁻¹ and A is a (Q²+Q+1,Q+1,1) difference set in cyclic H. Its overlap F=A∩A⁻¹ consists of the two primitive cube roots for even m, and is empty for odd m.
- The nontrivial eigenvalue for character χ is 2 Re χ(A)−χ(F), with |χ(A)|=√Q. Thus all nontrivial eigenvalues have absolute value at most 2√Q+|F|, compared with degree 2(Q+1)−|F|.
- Every nonadjacent pair has exactly 2, 4, or 6 common neighbors. The graph has diameter two for m≥2 and is complete when m=1.

## Singer identification

The map x→x^(Q−1) identifies K^×/E^× with H. Under it, the E-projective line Tr_(K/E)(x)=0 maps exactly to A, since dividing x+x^Q+x^(Q²)=0 by x gives 1+a+a^(Q+1)=0. This is the trace-zero model of [Singer’s cyclic difference set](https://personal.ntu.edu.sg/bernhard/Publications/pub/Singer.pdf). Directly, any nonidentity g multiplying A carries its associated projective line to a distinct line: otherwise two nonzero E-linear forms x↦Tr(x) and x↦Tr(cx) have the same kernel, forcing c∈E^× by nondegeneracy of trace. The lines meet at precisely one projective point. Hence each g≠1 has one difference representation a/b with a,b∈A, and summing over characters gives |χ(A)|²=Q when χ is not trivial.

The fractional orientation law from the local proof identifies S=A∪A⁻¹. Alternatively, if a^(Q+1)=a+1 the norm-one equation gives a^Q=(a+1)/a, and inversion gives the other orientation. A and A⁻¹ meet exactly at the primitive cube roots, because their two orientation identities coincide exactly at the fixed points of the fractional map. This also proves the eigenvalue formula from convolution on H.

## Pair codegrees and an absolute trace test

Use group convolution with counting measure. The two mixed products A*A⁻¹ and A⁻¹*A each have value one at g≠1 by the difference-set law. They yield two candidate shared neighbors of 1,g. A collision between these two candidates forces a=b⁻¹ in the unique difference representation g=a/b, so both lie in F and then g∈F. Thus they are distinct whenever g is a nonedge. Each same-side product has at most two representations, since ab=cd with a,b,c,d∈A implies identical unordered pairs by uniqueness of nonzero differences. Hence the common-neighbor bound is two to six at nonedges. Such a count is even: the involution taking an intermediate vertex s to g/s has fixed point only at √g, and S is stable under squaring and its inverse (the field is binary and finite). So a fixed point is impossible when g∉S.

For exact counts at a specified g, put d_g=g^(Q+1)+g+1. Then the number P(g) of ordered decompositions g=ab in A is

    P(g) = 1                                if d_g=0,
    P(g) = 2·1_{Tr_(K/F₂)(g/d_g²)=0}        otherwise.

Indeed a,b must have sum d_g by applying Q-Frobenius to their product. Conversely, if X²+d_g X+g splits over K with distinct roots a,b, neither root is 0 or 1. Their two Q-powers and their two images under T⁻¹(x)=(x+1)/x have the same sum and product: the sum is d_g/g and the product is g^Q. Thus the two maps agree on the pair either pointwise or after swapping it. Since the fractional map commutes with Frobenius and both cube to the identity on K, an extra transposition is impossible for distinct roots. Both roots are therefore in A. Splitting of the quadratic is the displayed absolute trace test. When d_g=0, g∈A, and its unique square root lies in A because A is stable under squaring.

For all fields, the complete answer for the codegree function is the expansion of (1_A+1_(A⁻¹)−1_F) convolved with itself. In particular at odd m and nonedge g it is just 2+P(g)+P(g⁻¹); even m has the explicit rank-two correction obtained by summing translations by the two elements of F. The replay verifies that correction and the quadratic trace condition against direct pair counts over m=1,…,4.

```js
function census(m,f){
 const Q=2**m,K=Q**3,N=Q*Q+Q+1;
 function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&K)a^=f;}return c;}
 function pow(a,k){let b=1;while(k){if(k&1)b=mul(a,b);a=mul(a,a);k>>=1;}return b;}
 const H=[], ix=new Map;
 for(let i=0,a=1,step=pow(2,Q-1);i<N;i++,a=mul(a,step)){if(ix.has(a))throw Error("field order");H.push(a);ix.set(a,i);}
 if(pow(2,K-1)!==1||(()=>{let tests=new Set;for(let i=0,a=1;i<K-1;i++,a=mul(a,2)){if(tests.has(a))return true;tests.add(a);}return false;})())throw Error("not primitive");
 const A=new Set, S=new Set;
 H.forEach((a,i)=>{if((1^a^pow(a,Q+1))===0)A.add(i);if(ix.has(a^1))S.add(i);});
 const C=new Uint8Array(N);
 for(const x of A)for(const y of A)C[(x-y+N)%N]++;
 if(A.size!==Q+1||C[0]!==Q+1||C.slice(1).some(a=>a!==1)||S.size!==2*(Q+1)-(m%2?0:2))throw Error("Singer");
 for(let i=0;i<N;i++)if(S.has(i)!==(A.has(i)||A.has((N-i)%N)))throw Error("symmetrization");
 const codeg=new Uint8Array(N),hist=[{},{}];
 for(const x of S)for(const y of S)codeg[(x+y)%N]++;
 for(let i=1;i<N;i++){const h=hist[S.has(i)?1:0],b=codeg[i];h[b]=(h[b]||0)+1;}
 if(Object.keys(hist[0]).some(x=>+x<2||+x>6))throw Error("nonedge");
 const tr=x=>{let a=0;for(let j=0;j<3*m;j++){a^=x;x=mul(x,x);}return a;};
 const prodCount=i=>{
  const g=H[(i%N+N)%N],d=pow(g,Q+1)^g^1;
  return d===0?1:(tr(mul(g,pow(mul(d,d),K-2)))===0?2:0);
 };
 const F=[...A].filter(i=>A.has((N-i)%N));
 for(let i=0;i<N;i++){
  const low=F.reduce((s,t)=>s+Number(A.has((i-t+N)%N))+Number(A.has((t-i+N)%N)),0);
  const high=F.reduce((s,t)=>s+F.filter(u=>(u+t)%N===i).length,0);
  if(codeg[i]!==2*(i===0?Q+1:1)+prodCount(i)+prodCount(-i)-2*low+high)
   throw Error(["codegree",m,i]);
 }
 return [m,A.size,S.size,hist];
}
console.log([[1,11],[2,67],[3,529],[4,4179]].map(x=>census(...x)));
```

Archive draw: the [Singer three-fold multiplier](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) suggests separating the trace-zero cycle from its symmetrization. The [Witt closed-walk census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e) motivates keeping the same-side and mixed products separate rather than fitting the codegree from a spectral bound.
