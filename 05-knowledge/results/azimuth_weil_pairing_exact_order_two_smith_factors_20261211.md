# Exact order-two Smith factors for the Weil-pairing graph

The [external-prime Jordan calculation](https://github.com/eliottcassidy2000/math/blob/f98efd2611ecebbe08d5a611eace81c88f8576ec/05-knowledge/results/kaczynski_weil_pairing_external_prime_jordan_rank_20261211.md) counts nontrivial 2-primary cyclic factors. Here we separate the factors of **exact order two** from all higher powers, at every odd conductor. In particular the conductor supported on the five known Fermat primes has exactly **376,204,504** such factors, independently of lift depth. This counts cyclic summands of the Sylow 2 part, not elements of order two.

## Formula

Write \(S\) for the set of prime divisors of the odd conductor \(N\), and \(D=\prod_{p\in S}p\). A marked set \(T\subseteq S\) selects the two-dimensional blocks, while each unmarked \(p\) gives \(p-1\) scalar copies: the packet has multiplicity \(w_T=\prod_{p\notin T}(p-1)\). Let \(r=|T|\). Then the answer is
\[
 \sum_{T\subseteq S} w_T\,e(T)
\]
with
\[
 e(T)=
 \begin{cases}
 1_{\#\{p\in S:p\equiv1\bmod4\}\ {\rm odd}}, & r=0,\\
 0, & r>0,\ \text{all marked primes }1\bmod4,\\
 2^{r-2}, & \text{both residue classes occur in }T,\\
 (2^{r-1}-2^{\lfloor r/2\rfloor})/2, &
    r>0,\ \text{all marked primes }3\bmod4.
 \end{cases}
\]
The last line is zero for \(r=1,2\). Subtracting the displayed sum from the previously obtained 2-primary rank gives the exact number of factors of order at least four, without computing a high-depth Smith form. If \(3\) is the only prime \(3\bmod4\) and the number of other primes is even, only mixed packets contribute. For the five Fermat primes this gives half the difference between \(\prod(p+1)\) and \(\prod(p-1)\) over \(p=5,17,257,65537\).

## Proof

Work over \(\mathbb Z_2\). The lift size is odd, so its constant line splits from the sum-zero space; only the residue grid contributes. The residue-grid adjacency is the tensor of \(J_{p+1}-I\). Use the integral decomposition in the source note: \(p-1\) copies of \(-1\) and \(B_p=\begin{pmatrix}p&0\\1&-1\end{pmatrix}\). After removing a scalar sign from the Laplacian in a packet, it is \(tI-\bigotimes_{p\in T}B_p\) where \(t=D(-1)^{|S\setminus T|}\) is odd. For \(T=\varnothing\) this is \(t-1\); \(t\bmod4\) is the sign determined by the number of primes \(1\bmod4\).

Pick a marked prime \(a\), and put \(U=\bigotimes_{p\in T\setminus\{a\}} B_p\). Using the unit block \(-U\) in the lower left, eliminate half the matrix. The remaining Smith calculation is that of
\[
 Q=(tI-aU)(tI+U)=t^2 I+(1-a)tU-aU^2;
\]
indeed the Schur complement after a block row swap is \((tI-aU)U^{-1}(tI+U)\), and \(U^{-1}\) is a unit. The integral matrix \(Q\) is even, since \(U^2=I\bmod2\). The number of factors of valuation exactly one is therefore \(\operatorname{rank}_{\mathbb F_2}(Q/2\bmod2)\).

Let \(m=r-1\), write \(x_i=B_{p_i}+I\bmod2\) acting in the \(i\)-th slot, and \(d_i=(p_i-1)/2\bmod2\), with \(d_a\) defined similarly. Identify the tensor space with the regular module of \(R=\mathbb F_2[x_1,\ldots,x_m]/(x_i^2)\); \(x_i\) acts by multiplication, and \(U\bmod2=\prod_i(1+x_i)\) acts the same way. Since \(B_p^2=(p-1)B_p+pI\), modulo four we have \(U^2=I+2\sum_i d_ix_i\) (with any entrywise lift inside the factor 2). Thus \(Q/2\) acts modulo two by multiplication by
\[
 d_a\left(1+\prod_i(1+x_i)\right)+\sum_i d_i x_i.
\]
If a prime \(1\bmod4\) is marked, choose it as \(a\). The answer is then zero if the displayed linear form vanishes; otherwise a linear change of variables makes it \(x_1\), of rank \(2^{m-1}\). In the remaining case every prime is \(3\bmod4\), and the multiplier is \(F=\sum_{|I|\ge2}\prod_{i\in I}x_i\).

The quadratic part of \(F\) has alternating matrix \(J+I\), of rank \(2\lfloor m/2\rfloor\): a vector in its kernel must be constant, and that constant vector is a kernel vector exactly when \(m\) is odd. Choose linear coordinates in which the quadratic is \(q=\sum_{j=1}^{\lfloor m/2\rfloor}x_{2j-1}x_{2j}\). There is at most one unpaired variable. Every monomial of degree \(k\ge3\) contains a paired variable \(x_i\), so remove its coefficient in degree \(k\) by adding the quotient monomial to the partner of \(x_i\). All these degree-\((k-1)\) substitutions can be made simultaneously: their linear part is the identity, they preserve the square-zero relations in characteristic two, and their cross terms and changes to higher terms have degree strictly larger than \(k\). Iterate to turn \(F\) into \(q\).

Multiplication by \(q\) is a square-zero differential. On each paired-variable factor, multiplication by \(x_{2j-1}x_{2j}\) pairs \(1\) with \(x_{2j-1}x_{2j}\) and leaves two independent homology classes. The whole complex is their tensor product with differential the sum, along with a two-dimensional zero differential for an unpaired variable if present. A tensor factor formed by a paired boundary and its preimage is contractible, so the homology dimension is \(2^{\lceil m/2\rceil}\). Subtract that from \(2^m\) and halve for the rank. This also handles \(m=0,1\).

The square-zero algebra here is a separate bridge to the binary/Nim work: the Jordan count alone sees at most one nilpotent coordinate modulo two, whereas dividing the first residual matrix by two can reveal an alternating form on all remaining coordinates. This proves only the first valuation split; it does not identify individual higher exponents.

## Independent replay

The following JavaScript runs direct modular pivoting at 4 and then at 2, without the polynomial normal form. It checks every residue pattern for up to seven marked axes and both values of \(t\bmod4\), and nine raw residue-grid Laplacians.

```js
console.log((()=>{
function kron(A,B){return A.flatMap(a=>B.map(b=>a.flatMap(x=>b.map(y=>(x*y)&3))));}
function sub(t,U){return U.map((u,i)=>u.map((x,j)=>((i===j?t:0)-x)&3));}
function one(M){
 const A=M.map(a=>a.slice()), n=A.length; let k=0;
 for(;k<n;k++){
  let i=k,j=k; outer:for(;i<n;++i)for(j=k;j<n;++j)if(A[i][j]&1)break outer;
  if(i===n)break;
  [A[k],A[i]]=[A[i],A[k]];
  for(const a of A)[a[k],a[j]]=[a[j],a[k]];
  for(i=k+1;i<n;i++){let c=A[i][k]*A[k][k];if(c&3)for(j=k+1;j<n;j++)A[i][j]=(A[i][j]-c*A[k][j])&3;}
 }
 let h=k;
 for(let j=k;j<n;j++){
  let i=h;while(i<n&&A[i][j]!==2)i++;
  if(i===n)continue;
  [A[i],A[h]]=[A[h],A[i]];
  for(i=h+1;i<n;i++)if(A[i][j])for(let z=j;z<n;z++)A[i][z]^=A[h][z];
  ++h;
 }
 return [k,h-k];
}
function count(P,t){
 let r=P.length,b=P.filter(x=>x%4===3).length;
 if(!r)return ((t-1)&3)===2?1:0;
 if(!b)return 0;
 if(b<r)return 2**(r-2);
 return (2**(r-1)-2**Math.floor(r/2))/2;
}
function assert(b){if(!b)throw Error('mismatch');}
let packets=0,grids=0;
for(let r=0;r<=7;r++)for(let mask=0;mask<2**r;mask++){
 let P=Array.from({length:r},(_,i)=>(mask>>i)&1?3:1);
 let U=P.reduce((u,p)=>kron(u,[[p,0],[1,3]]),[[1]]);
 for(const t of [1,3]){
  const [units,o]=one(sub(t,U));
  assert(o===count(P,t)&&units===(r?2**(r-1):0)); packets++;
 }
}
for(const P of [[3],[5],[7],[3,5],[3,7],[5,7],[3,5,7],[3,11,19],[5,13]]){
 let D=P.reduce((a,p)=>a*p,1), U=P.reduce((u,p)=>kron(u,Array.from({length:p+1},(_,i)=>Array.from({length:p+1},(_,j)=>+(i!==j)))),[[1]]);
 let exp=0;
 for(let s=0;s<2**P.length;s++){
  const T=P.filter((_,i)=>(s>>i)&1), S=P.filter((_,i)=>!((s>>i)&1));
  exp+=S.reduce((x,p)=>x*(p-1),1)*count(T,D*(-1)**S.length);
 }
 assert(one(sub(D,U))[1]===exp);grids++;
}
const prod=A=>A.reduce((a,b)=>a*BigInt(b),1n);
const F=[5,17,257,65537];
const fermat=(prod(F.map(p=>p+1))-prod(F.map(p=>p-1)))/2n;
return [packets,grids,String(fermat)];
})()); // [510, 9, '376204504']
```
