# Original coordinate stacks and the exact three-port splitting problem

December 19, 2026. Follow the coordinate stack below the [two-block splitting extraction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3ad6a1049ff5a3f0e6b743e681d135a1514a403/research/heraclitus-original-block-sum-seam-optimal-repair.md).

- [Original M60539, lines 126–147](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M60539.lean#L126-L147): `w198665` (`stack_eq_inf_comap`) imposes coordinate conditions by intersecting pullbacks; `w730841` (`inf_comap_le_of_sum_eq_one`) uses the identity isomorphism's coordinate resolution to sum the embedded pieces in a candidate container; `w911958` (`map_coordinate_le_stack`) includes each individual piece in the stack.
- [Reading edition, lines 132–153](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/C/CoordinateMatricesAndSubmoduleMapsPart2.lean#L132-L153): the matching names and proof use coordinate maps, the sum of their inclusion-projection products, and submodule closure under sums. This is a new dependency of the coordinate stack, not just a renaming of the previous block additivity statement.

The source constructs split stacks; it does not give the following optimization. We prove it in the ordinary finite-dimensional vector-space model, not as a new Lean build, a Frobenius transport, or an absolute shtuka.

## Three ports

Fix a subspace A≤X₁⊕X₂⊕X₃ and let K_i=ker(π_i|_A). The distance is δ(A,B)=dim A+dim B−2 dim(A∩B). Among all split subspaces B=⊕B_i the minimum is

    dim A − dim ker[(K₁⊕K₂⊕K₃) → A, (k₁,k₂,k₃) ↦ k₁+k₂+k₃].

Notably this is a relation **among the three coordinate kernels**, not three separate two-block defects. A diagonal line across the three ports has K_i=0 and has only the zero subspace as a nearest split. The plane x+y+z=0 has three distinct kernel lines with one relation, and its unique nearest split is the entire coordinate space. Both are distance one.

For the complete equality cases put C_i=K_i∩(K_j+K_k) and C=Σ C_i. Write Q_i=K_i/C_i. Every closest split comes from independently choosing S_i≤Q_i, lifting them inside K_i, summing the lifts with C to get D, and taking the split hull ⊕π_i D. These choices parametrize the optimizers bijectively. The distance **between** two of them is twice the sum of the three subspace distances between their S_i choices: each optional direction survives in exactly two ports.

## Proof

For any D≤A let H(D)=⊕π_i D, the smallest split carrier of D. When B is split and D=A∩B, H(D)≤B and A∩H(D)=D. Thus no optimal B contains any extra direction beyond H(D). For any D the gain against the zero split, using H(D), is at least
     
    2 dim D − Σ dim π_i(D) = Σ dim(D∩K_i) − dim D.

In fact the maximum of this expression over D gives the exact optimal gain: every B contributes no more than the expression at its intersection, and an H(D) for a maximizer cannot acquire a strictly bigger intersection with A, since that would strictly increase the expression while keeping its projections fixed.

Let U_i=D∩K_i. The displayed expression is the dimension of the kernel of addition on ⊕U_i, minus the codimension of ΣU_i in D. The kernel embeds into the full relation space for the K_i. The upper bound is attained by D=ΣK_i. Equality is equivalent to D=ΣU_i and the addition relation space for the U_i being the full one. Its i-th projected image in K_i is C_i, so the latter condition is precisely C_i≤U_i for every i.

The image of K_i in (ΣK_i)/C is canonically Q_i: if k_i lies in C, subtract the C_i part of a presentation as a sum of C_j's, and the remainder is in K_i∩(K_j+K_k). The images of the three K_i are independent in the quotient, since any relation can be changed into an exact zero sum by subtracting the C_i parts. Hence D runs exactly over the inverse images of the stated independently chosen S_i. For port ℓ, π_ℓ induces an injection of the sum of the other two Q_i into π_ℓ(ΣK_i)/π_ℓ(C): a zero there gives a representative in K_ℓ after subtracting C, and directness in the quotient kills both other components. It annihilates Q_ℓ. Thus in that port the distance between projected choices is the sum of the other two distances; the source's block additivity (or ordinary dimension) sums over the three ports. This gives the factor two and completes the equality classification.

## Exact replay

All 2,825 subspaces of F₂⁶ against all 125 split subspaces for three two-dimensional blocks: 353,125 distances. There are 125, 972, 1,512 and 216 spaces at minimum split distance 0,1,2 and 3, respectively. Separately the lifted metric is checked on all 12,024 strict pairs of co-optimal repairs.

```js
function lattice(n) {
 const levels=Array.from({length:n+1},()=>new Set());levels[0].add(1n);
 for(let d=0;d<n;d++)for(const A of levels[d]){
  const a=words(A,1<<n);
  for(let v=1;v<1<<n;v++)if(!(A>>BigInt(v)&1n)){
   let B=A;for(const u of a)B|=1n<<BigInt(v^u);levels[d+1].add(B);
  }
 }
 return levels.flatMap((S,d)=>[...S].map(A=>[A,d]));
}
function words(A,N=64){return Array.from({length:N},(_,i)=>i).filter(i=>A>>BigInt(i)&1n);}
function plus(A,B){let C=0n;for(const a of words(A))for(const b of words(B))C|=1n<<BigInt(a^b);return C;}
function dim(A){let t=0;for(;A;A&=A-1n)t++;return Math.log2(t);}
const l=lattice(2),full=lattice(6),B=[],K0=[0n,0n,0n];
for(let w=0;w<64;w++)for(let i=0;i<3;i++)if((w>>(2*i)&3)===0)K0[i]|=1n<<BigInt(w);
for(const [U,u] of l)for(const [V,v] of l)for(const [W,w] of l){
 let P=0n;for(const i of words(U,4))for(const j of words(V,4))for(const k of words(W,4))P|=1n<<BigInt(i+4*j+16*k);
 B.push([P,u+v+w]);
}
const g=[1,2,5,16,67],tally={};let paired=0;
for(const [A,a] of full){
 const K=K0.map(M=>A&M), C=K.map((z,i)=>z&plus(K[(i+1)%3],K[(i+2)%3]));
 const D1=plus(K[0],plus(K[1],K[2])),D0=plus(C[0],plus(C[1],C[2]));
 const cost=a+dim(D1)-K.reduce((s,k)=>s+dim(k),0);
 let count=0,best=Infinity;const opt=[];
 for(const [P,p] of B){
  const D=A&P,d=a+p-2*dim(D);
  if(d<best){best=d;count=0;}if(d===best)count++;
  if(d===cost){
   opt.push([P,p,K.map(k=>D&k)]);
   if((D&D0)!==D0||(D&D1)!==D||plus(D&K[0],plus(D&K[1],D&K[2]))!==D)throw Error('wrong optimizer');
  }
 }
 const predicted=K.reduce((v,k,i)=>v*g[dim(k)-dim(C[i])],1);
 if(best!==cost||count!==predicted)throw Error('mismatch');
 tally[cost]=(tally[cost]??0)+1;
 for(let i=0;i<opt.length;i++)for(let j=0;j<i;j++){
  const [P,p,U]=opt[i],[Q,q,V]=opt[j];
  const sum=U.reduce((v,x,h)=>v+dim(x)+dim(V[h])-2*dim(x&V[h]),0);
  if(p+q-2*dim(P&Q)!==2*sum)throw Error('wrong optimum distance');
  paired++;
 }
}
console.log({n:full.length,products:B.length,pairs:full.length*B.length,paired,tally});
```
