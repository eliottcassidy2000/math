# The two-payment exchange graphs: exact integral groups

The [physical distance calculation](https://github.com/eliottcassidy2000/math/commit/926f3563b22591691906121eec8e08059ab5bd10) gives two independent payer coordinates. For a change of one payer, seam-center to arm costs 3, and arm to different arm costs 5. Thus with both centers allowed the budget-3 graph is S_k square S_k (Cartesian product), where S_k has k leaves. At budget 5 no simultaneous change is yet possible (minimum cost 6), and the graph is K_(k+1) square K_(k+1). With both centers barred the budget-5 graph is K_k square K_k. In the decagon application k is even, since there are an odd number of each mirror type.

Write C_d for a cyclic group of order d and K(G) for the torsion of the full integral Laplacian cokernel. The groups are:

* Even k: K(S_k square S_k) = C_2^((k-2)^2) + C_(k+1) + C_(2(k+2))^(2k-2).
* Odd k: K(S_k square S_k) = C_2^((k-1)^2) + C_(2(k+1)) + C_(k+2)^(2k-2).
* For m>=2: K(K_m square K_m) = C_(2m)^((m-2)^2+1) + C_(2m^2)^(2m-4).

These are cyclic decompositions, not necessarily ordered invariant factors. The two-arm budget-3 group is C_8 + C_24, not a group of exponent 12 as a naive direct use of the eigenvalues could suggest. For any even k the true exponent is 2(k+1)(k+2), twice the lcm of the nonzero eigenvalues. The smaller local blocks agree with the independent 3-adic discussion in spirit: the useful splitting is over the integral lattice at the prime, not just over Q.

## Proof

For each prime work over Z_p. Cartesian products use the Kronecker sum, so an invariant direct-sum decomposition on each factor gives direct-sum blocks on the product. Write b=k+1 and q=k+2.

If k is a unit, split the leaf coordinates as the sum-zero space (k-1 copies of eigenvalue 1) and the constant leaf vector, keeping the center in the latter block. The two-dimensional center/constant-leaf block, in a basis starting with the all-ones vector, is A = [[0,-1],[0,b]]: the second vector can be chosen to be the center. Changing its sign replaces -1 by 1. The A+I block has a unit pivot and determinant q. In A Kronecker-summed with itself, the first two nonzero elementary factors are units (a 2-by-2 minor is ±1), the free rank is one, and the gcd of the 3-by-3 minors is 2b. In fact, restricting to columns 1,2,3 in zero-based indexing, the top three rows give a minor of absolute value 2b; the other three minors are multiples of 2b. The identity-with-identity blocks are scalars 2. This gives the stated odd-k formula at 2, and gives the odd parts at any prime dividing b or q. For an odd p dividing k, no torsion occurs: p does not divide the tree count 2b * 2^((k-1)^2) * q^(2k-2) from the Laplacian spectrum. This also completes odd-k and even-k gluing for all odd p.

For even k at 2, b is a unit. Split off the all-ones vector using the coordinate sum divided by b. On the sum-zero space, use the leaf entries x to specify the center entry -sum(x). The resulting matrix is I+J on k coordinates, with J the all-ones matrix. Write u=(1,...,1), w=e_1, and use e_i-e_1 for 2<=i<=k-1. These vectors form an integral basis and J sends (u,w) to (ku,u), annihilating the others. Thus I+J is the identity on k-2 coordinates and B=[[b,1],[0,1]] on the remaining two. Blocks paired with the all-ones summand do not give 2-torsion. B+I has a unit pivot and determinant 2q; identity paired with identity gives (k-2)^2 scalars 2. Finally B with B has matrix
```
[2b  1  1  0]
[ 0  q  0  1]
[ 0  0  q  1]
[ 0  0  0  2]
```
with a unit 2-by-2 minor, 3-by-3 minor gcd 2q, and determinant 4bq^2. Both remaining factors therefore have 2-adic valuation v_2(2q). The full high-valuation multiplicity is 2(k-2)+2 = 2k-2. Pairing these with their odd parts at q gives the claimed cyclic summands. Because b and q are coprime, the two sources of odd torsion do not overlap.

For K_m the Laplacian is mI-J. The same integral basis on m coordinates gives m-2 scalars m and a block [[0,-1],[0,m]]. The latter paired with itself has one free factor and one nonunit factor 2m, by the A calculation. The mixed blocks have one nonunit factor 2m^2, and the scalar pairs are 2m. This decomposition works globally over Z without prime-by-prime gluing.

This also gives a reusable local algorithm for unequal star sizes: select the A or 0-plus-B chart for each coordinate at the prime, and read the Kronecker sums of the resulting blocks. A coefficient multiplying one payment's Laplacian can simply be carried on its blocks; it is not legitimate to tensor the unweighted Smith lists.

## Independent replay

The script builds the actual reduced graph matrices, not the small blocks from the proof. It checks 138 prime/graph pairs for stars through 12 leaves and rook graphs through side 12. No enumeration is needed for the formulas above.

```js
function lap(k, complete) {
  const m = k + (complete?0:1), n=m*m;
  const adj=(a,b)=>a!==b && (complete || !a || !b);
  const L=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++) for(let j=0;j<i;j++){
    const a=i%m,b=j%m,c=i/m|0,d=j/m|0;
    if((a===b && adj(c,d)) || (c===d && adj(a,b))){
      L[i][j]=L[j][i]=-1;L[i][i]++;L[j][j]++;
    }
  }
  return L.slice(1).map(r=>r.slice(1));
}
function valuation(x,p){let v=0;while(x && x%p===0){x/=p;v++;}return x?v:Infinity;}
function observed(L,p){
  const n=L.length, M=p**(p===2?9:6), A=L.map(r=>r.map(x=>(x+M)%M)), out=[];
  function inv(a,m){let t=0,u=1,b=m;while(a){const q=Math.floor(b/a);[b,a]=[a,b%a];[t,u]=[u,t-q*u];}if(b!==1)throw Error('nonunit');return (t%m+m)%m;}
  for(let i=0;i<n;i++){
    let b=i,c=i,v=Infinity;
    for(let j=i;j<n && v;j++)for(let r=i;r<n && v;r++) {
      const w=valuation(A[j][r],p);if(w<v){v=w;b=j;c=r;}
    }
    if(!Number.isFinite(v))throw Error('precision '+[p,n,i]);
    if(v)out.push(v);
    [A[b],A[i]]=[A[i],A[b]];
    for(let j=i;j<n;j++)[A[j][c],A[j][i]]=[A[j][i],A[j][c]];
    const q=p**v, mm=M/q, u=inv(A[i][i]/q,mm);
    for(let j=i+1;j<n;j++){
      const f=(A[j][i]/q*u)%mm;if(!f)continue;
      for(let r=i+1;r<n;r++)A[j][r]=((A[j][r]-f*A[i][r])%M+M)%M;
    }
  }
  return out.join();
}
function expected(k,complete,p){
  const f=[];
  const add=(d,m)=>{const v=valuation(d,p);if(v)for(let i=0;i<m;i++)f.push(v);};
  if(complete){
    add(2*k,(k-2)**2+1);add(2*k*k,2*(k-2));
  }else if(k%2){
    add(2,(k-1)**2);add(2*(k+1),1);add(k+2,2*(k-1));
  }else{
    add(2,(k-2)**2);add(k+1,1);add(2*(k+2),2*(k-1));
  }
  return f.sort((a,b)=>a-b).join();
}
let cases=0;
for(const complete of [false,true])for(let k=complete?2:1;k<=12;k++){
 const L=lap(k,complete);
 for(const p of [2,3,5,7,11,13]){
   if(observed(L,p)!==expected(k,complete,p)) throw Error([k,complete,p]);
   cases++;
 }
}
console.log(cases+' independent reduced-Laplacian checks passed');
```
