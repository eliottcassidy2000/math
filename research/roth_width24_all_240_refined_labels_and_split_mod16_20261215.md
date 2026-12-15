# All 240 surviving width-24 refinements have a full continuation

Use the exceptional width-24 four-moment coarse label of [Hadamard](https://github.com/eliottcassidy2000/math/blob/45093b60dc628f8311dc5fcf4be8251cc593e85c/research/roth_dyadic_fourth_mod64_exact_4095_of_4096_at_24_20261215.md). Write \(R=2U-W\) and \(Q=V-2W\). The next-bit requests in this note prescribe \((Z,W,R,Q)\) modulo \((16,32,64,128)\). [Gauss’s split-mod-8 solution](https://github.com/eliottcassidy2000/math/blob/abe853df64073e2eec8c13290b031d98588b6bbd/research/roth_dyadic_fourth_full_lift_all_4095_refined_labels_20261215.md) continued 192 of 256 requests. **All 48 of the remaining requests not already forbidden mod 64 have full continuations**, after allowing the short parity rail to split mod 16 instead. This does not assert that every infinite continuation of each of the 240 requests is attainable.

## Complete finite calculation

At the coarse label \((0,4,12,12)\) modulo \((4,8,16,32)\), enumerate the four mod-4 residue occupancies, then split each into its two mod-8 classes. At a fixed mod-8 seed, shifting a variable by \(8h\) changes the next label by the one-bit vector \((F(r+8)-F(r))h\), with \(F(r)=(r,r^2,2r^3-r^2,r^4-2r^2)\). The linearity modulo the next label follows directly by binomial expansion, or by the normalized formulas in Gauss’s note. One shift choice per occupied class suffices to generate the whole finite span: additional variables in that class duplicate the same vector. The following exact certificate checks 240 total and 192 with a mod-8 split in the short rail.
~~~js
const mod=(x,n)=>(x%n+n)%n, scale=[8,16,32,64];
const F=r=>[r,r*r,2*r**3-r*r,r**4-2*r*r];
const sum=(v,x,n)=>v.map((a,j)=>a+n*F(x)[j]);
const all=new Set, split=new Set, coarse=[0,4,12,12], coarseM=[4,8,16,32];
for(let a=0;a<=24;a++)for(let b=0;b<=24-a;b++)for(let c=0;c<=24-a-b;c++){
 const counts=[a,b,c,24-a-b-c];
 const seed=counts.reduce((v,n,r)=>sum(v,r,n),[0,0,0,0]);
 if(seed.some((x,j)=>mod(x,coarseM[j])!==coarse[j]))continue;
 const rail=counts.findIndex((n,r)=>n===4 && counts[(r+2)%4]===0);
 if(rail<0||counts[(rail+1)%4]===0||counts[(rail+3)%4]===0)throw Error("family");
 function visit(i,t){
   if(i<4){for(let k=0;k<=counts[i];k++)visit(i+1,[...t,k]);return;}
   let y=[0,0,0,0], span=new Set([0]);
   for(let r=0;r<8;r++){
     const n=r<4?counts[r]-t[r]:t[r-4]; if(!n)continue;
     y=sum(y,r,n);
     const g=F(r+8), f=F(r);
     const bit=g.reduce((x,z,j)=>x|(((z-f[j])/scale[j]&1)<<j),0);
     for(const w of [...span])span.add(w^bit);
   }
   for(const w of span){
      const key=y.map((z,j)=>mod(z,2*scale[j])^(scale[j]*(w>>j&1))).join();
      all.add(key); if(t[rail]>0&&t[rail]<4)split.add(key);
   }
 }
 visit(0,[]);
}
if(all.size!==240||split.size!==192)throw Error("counts");
~~~

## Continue the previously uncovered finite packets

For the 48 remaining requests, a realizing residue seed has an unsplit four-entry short rail mod 8. The proof of the finite span shows that the contribution of lifts by \(+8\) on that short rail depends only on their parity in the request. Keep all other lifted seed inputs, and use one short-rail \(+8\) shift if odd or two if even. This now gives both short-rail residues mod 16 while preserving the entire prescribed label. The two long-rail mod-4 classes remain occupied.

Mark one representative per long-rail mod-4 class, and one in each of the two short-rail mod-16 classes. Let the marks be \(r_i\), and let \(D=(j r_i^{j-1})_{1\le j,i\le4}\). The exact chart map for shifts \(16h_i\) in the four original moments is \(D^{-1}\Delta(P_1,P_2,P_3,P_4)/16\). To see integrality and the mod-two solve, its \(i\)th coordinate equals
\[
 \sum_j \frac1{16}\int_{r_j}^{r_j+16h_j}
       \frac{\prod_{\ell\ne i}(x-r_\ell)}{\prod_{\ell\ne i}(r_i-r_\ell)}\,dx.
\]
The denominators of the Lagrange polynomials have valuations \(3,3,1,1\): the short pair differs by 8 modulo 16, the long pair by 2 modulo 4, and all cross-parity differences are odd. The coefficient on \(h_j^k\) is \(16^{k-1}/k\) times the degree-\((k-1)\) Taylor coefficient of the Lagrange polynomial. The linear piece is the identity and higher coefficients are integral; degrees \(3,4\) vanish modulo two. In each short row the quadratic coefficients mod two are 1 on the two short columns and zero on the two long columns: modulo two the numerator polynomial has a simple root at the short parity and a double root at the long parity. The long rows have no surviving quadratic coefficient. Therefore the mod-two value map simply swaps the two short bits, and the Jacobian is identity mod two. Unit Hensel lifting now realizes the whole chart lattice coset. All its members retain the given finite label, since marked shifts by 16 preserve the required four moduli by the binomial theorem.

This constructs a full-rank neighborhood for every surviving finite request, including all 48 missed by mod-8 splitting. It is a statement about a local fixed-width moment model, not the allowed slip count or source height estimate in the released Roth proof.

The organizing distinction between [rational jet and residual scalar](https://github.com/eliottcassidy2000/abstract-structures/commit/89c8af4bba3888ad260d219e065756df1c96c128), [marked mixed-strip lattice](https://github.com/eliottcassidy2000/translations/commit/42bca5f69e397b112b4c3cc5e4cc0c0ca2c31b82) and [zero-price Roth tie conditions](https://github.com/eliottcassidy2000/each-problem/commit/158a03ba25e352f07a2246162e3d0ceff705a5c3) is useful here: the finite read, choice of seed, and lattice of independently controllable higher reads are not interchangeable.
