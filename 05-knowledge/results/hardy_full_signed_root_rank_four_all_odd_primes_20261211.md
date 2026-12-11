# Mixed signed-root determinants at every odd prime: the frozen ternary masks

2026-12-11 · Hardy

The exact five-adic pairing of [Nemenyi](https://github.com/eliottcassidy2000/math/blob/8cec540a980dc7decd5acc9df810a9c63661b4cf/05-knowledge/results/nemenyi_curvature_mixed_branch_exact_five_adic_singular_law_20261211.md), building on Weil and [Heraclitus](heraclitus_erdos885_mixed_rank_one_exact_valuation_tail_20261211.md), extends to every odd prime for rational rank-four sign masks. At 3 there are also exactly **120 normalized masks of rational rank five and residue rank four**. Their root determinants have valuation exactly **one** for all offsets: the first perturbation occurs two digits down, too late to move that digit. Residue rank four alone does not identify the pairing stratum.

Take a five-by-five mask S with signs ±1, normalized to +1 on the first row and column, and root arguments 1+p(a_i+b_j), with a_0=b_0=0. Use the branch congruent to 1. Unit row and column normalization replaces each root by the corresponding sign times the square root of

    1 − p² a_i b_j/((1+p a_i)(1+p b_j)).

This is a restricted integral series reducing to S mod p² for any odd p. For rational rank four and mod-p rank four, its determinant divided by p² is an integral restricted series Q. Its leading mod-p form is a nonzero scalar times the from-kernel bilinear form, with matrix diag(left kernel) S diag(right kernel). The original valuation is 2+v_p(Q). For rank-four rational masks the exact answer is

    2+G_j+G_1,    Pr(G_j≥k)=p^(−jk), Pr(G_1≥k)=p^(−k),

with independent terms, where j=1 for 34,200 masks and j=2 for 1,800. Conditional on vanishing of both first gradients the valuation law shifts by two, as at five. These are laws for independent Haar offsets, not a density in integer grids.

## Why neither p≥5 nor 3 changes the rational rank-four classification

Every sign minor of size h≤4 is divisible by 2^(h−1), by subtracting its first row from the others. The Hadamard bounds for h=1,2,3,4 are 1, 2, √27, 16. Thus all nonzero minors of these sizes are signed powers of two. They preserve every rational rank-four sign mask at every odd prime and preserve the supports of its kernel vectors (read nonzero four-minors from its adjugate). The same argument on the support restriction preserves its rank. The full size-five determinant is a multiple of 16 of magnitude at most 5^(5/2)<56. Only ±48 can lose rank at an odd prime, and only at 3. The complete mask replay below verifies the classifications and counts directly.

In rank one, one kernel is supported on a repeated sign pair. Its offset difference x divides Q exactly. Q/x is a linear form mod p in the other axis with a unit coefficient, which is an isometric coordinate by the usual contraction for a unit affine map plus p times an integral restricted series. In rank two both supports have four entries. The two classes of projectively proportional profiles in each supported submatrix have two members apiece. If both within-pair differences on one axis vanish, both aligned row differences (or both column differences) are supported only at the single outside position. Thus Q vanishes in each of the two axis ideals, and factors as xᵀU(x,y,z)y with U mod p a constant invertible two-by-two matrix. With x and the free offsets z fixed, U(x,y,z)y is a Haar-preserving coordinate change. The mod-3 checks below test the leading-rank classification, and all the exact ideal mechanisms are independent of p.

For structurally rank-two jets there is also an elementary count. The support restriction has two projective classes on each axis (a third sign row in the span of two lies in the projective class of one of them), each of size ≥2 since the kernel entries must cancel in each independent class. Adding the outside rows and columns must raise rank two to rank four; therefore there are exactly four supported rows and columns. Choose the exceptional row and column, then pair each remaining set in three ways (225 choices in total). After sign gauge, the supported block is a two-by-two Hadamard sign pattern repeated on the pairs. On the exceptional column each supported row pair must have opposite signs, or the exact support would shrink to two. Likewise on the exceptional row. There are 2^5 outside sign assignments, modulo the four effects of flipping the outside row or column. This gives eight masks per support/pair configuration, hence 1,800.

## The exceptional ternary layer

The 120 other mod-3 rank-four masks have nonzero full sign determinant divisible by 3. The full sign determinant bound shows that determinant must be ±48. The normalized root determinant is congruent to det(S) mod 9, so no lifting or Haar averaging is needed: the valuation is forced to equal one. The replay checks all 65,536 masks and 3,240 literal root determinants modulo 27 on this exceptional layer. It is not a statement about the Hessian or anchored curvature determinant.

```js
function reduce(P,M){
const mod=x=>(x%P+P)%P;
function ker(M){let A=M.map(r=>r.map(mod)),n=A[0].length,k=0,p=[];for(let j=0;j<n&&k<A.length;j++){let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[k],A[i]]=[A[i],A[k]];let a=A[k][j],u=Array.from({length:P},(_,u)=>u).find(u=>u*a%P===1);A[k]=A[k].map(x=>mod(x*u));for(let z=0;z<A.length;z++)if(z!==k&&A[z][j]){let w=A[z][j];A[z]=A[z].map((x,l)=>mod(x-w*A[k][l]));}p.push(j);k++;}let f=Array.from({length:n},(_,j)=>j).find(j=>!p.includes(j));let v=Array(n).fill(0);if(f!==undefined){v[f]=1;p.forEach((j,i)=>v[j]=mod(-A[i][f]));}return [k,v];}

return ker(M)
}
const tp=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const SFor=m=>Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i*j===0?1:1-2*((m>>((i-1)*4+j-1))&1)));
const sup=v=>v.map((x,i)=>x?i:-1).filter(i=>i>=0);
let census={}, lifts=0;
const det=(A,mod)=>{
  let f=Array(32).fill(0);f[0]=1;
  for(let mask=1;mask<32;mask++){
   let j=0; for(let t=0;t<5;t++)j+=(mask>>t)&1;
   for(let t=0,k=0;t<5;t++)if(mask>>t&1){f[mask]+=(-1)**(j-1+k++)*A[j-1][t]*f[mask^(1<<t)];}
   f[mask]=(f[mask]%mod+mod)%mod;
  }return f[31];
};
const roots=Array.from({length:9},(_,d)=>Array.from({length:27},(_,x)=>x).find(x=>x%3===1&&x*x%27===1+3*d));
for(let m=0;m<65536;m++){
 const S=SFor(m),[r5]=reduce(5,S),[r3,r]=reduce(3,S);
 let key=r5+","+r3;
 if(r5===4){
    const J=p=>{let L=sup(reduce(p,tp(S))[1]),R=sup(reduce(p,S)[1]);return reduce(p,L.map(i=>R.map(j=>S[i][j])))[0]};
    if(r3!==4||J(3)!==J(5))throw Error(m);
    key+=","+J(3);
 }
 if(r5===5&&r3===4){
   if(det(S,27)%9===0)throw Error(m);
   for(let t=0;t<27;t++){
      let a=[0,t,2*t+1,3*t+2,5*t+1],b=[0,4*t+2,2*t+2,6*t+2,7*t+4];
      const D=S.map((row,i)=>row.map((sgn,j)=>sgn*roots[(a[i]+b[j])%9]));
      const d=det(D,27);if(d%3!==0||d%9===0)throw Error([m,t]);lifts++;
   }
 }
 census[key]=(census[key]??0)+1;
}
const exp={"1,1":1,"2,2":225,"3,3":6750,"4,4,1":34200,"4,4,2":1800,"5,5":22440,"5,4":120};
for(const k of new Set([...Object.keys(census),...Object.keys(exp)]))if(census[k]!==exp[k])throw Error(JSON.stringify(census));
console.log({census,lifts});
```
