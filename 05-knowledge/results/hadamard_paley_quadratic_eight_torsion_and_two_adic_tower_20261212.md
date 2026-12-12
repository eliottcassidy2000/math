# The marked card predicts eight-torsion after the quadratic extension

Combine [Euler’s marked mod-4 Frobenius read](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1) with an integral identity on the full Tate lattice. Let a split even Paley card have Jacobian J over F_q, with T=T_2J and F=I+2B. Its rational branch differences identify V=T/2T with the even vertex subsets modulo complement. The marked card reads the matrix B mod 2 through its pairing with the Weil form.

**Over an extension of degree n=2^s u with s≥1 and u odd, all J[2^(s+1)] is rational. The marked two-torsion classes with a rational lift to order dividing 2^(s+2), via multiplication by 2^(s+1), form exactly**
```
ker(B(B+I) mod 2) = ker(B mod 2) direct-sum ker(B+I mod 2).
```
For a tournament (q≡3 mod 4) the two summands have equal dimension. Thus the number of directions getting one extra bit over any even extension is exactly twice the base halving rank. At quadratic depth the marked eight-torsion is predictable without computing any of the half-point square roots that are needed to read base-field eight-torsion.

Proof: F²−I=4B(B+I). For j≥1, F^(2^j)≡I mod 4, so the ratio (F^(2^j)+I)/2 is an integral automorphism reducing to I. An odd-power comparison contributes an integral unit geometric sum as well. It follows that F^n−I is 2^(s+1)B(B+I) times a commuting integral unit reducing to I mod 2. The lift criterion follows from this equation modulo 2^(s+2). The kernel splits by coprimality of X and X+1. Finally F has similitude q, so B+B^dagger=((q−1)/2)I mod 2. When q≡3 mod 4 this makes B+I the adjoint of B modulo 2 and their kernels have the same dimension. The twist is visible in the *other* kernel: twisting sends F to −F and hence B to −I−B.

In [the two six-card collision over F_19](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53), the common even-extension Frobenius polynomial therefore still allows different 2-primary structure. Euler gives base halving dimensions one and two. The exact groups killed by 8 over F_(19²) are respectively C8²×C4² and C8⁴, of orders 1024 and 4096. Both Jacobians have the same **total** number of rational points there. These are comparisons of the original cards, not Paley tournaments over the even field.

## All 2-primary groups are compiled from base plus twist

Write e_i and f_i for the 2-adic Smith exponents of F−I and F+I; equivalently they describe the rational 2-primary groups of J and its quadratic twist at the base. For odd extension degrees the exponents remain e_i. For degree 2^s times an odd integer, collect every exponent strictly greater than 1 in both lists, shift it by s, and fill the remaining slots of the total 2g with exponent s+1. This is the entire list, not just the rank at the first extra bit.

Indeed the Fitting split of B mod 2 into its generalized zero, generalized one, and other eigenspaces lifts to a direct sum of T by the coprime factorization of the characteristic polynomial over Z_2. On the zero-block B+I is a unit, on the one-block B is a unit, and on the remaining block both are units. Thus the positive Smith exponents of B(B+I) consist exactly of those of B and of B+I, with zeros filling to 2g. F−I=2B and F+I=2(B+I) prove the stated list after including the scalar 2^(s+1). Finite rational torsion is the cokernel of the return on T because F^n−I is invertible on T tensored with Q_2. No across-characteristic transport is used.

## Replay

The integral Smith law is checked modulo 2^17 for 6,480 return matrices, comparing 29,160 exponents. The test includes arbitrary F congruent to I mod 2, so it checks the lattice identity without assuming a favorable symplectic basis.

```js
function replay(){
const K=17,B=1n<<BigInt(K),M=B-1n,z=x=>x&M;
function pow(A,e){
 const n=A.length;
 let T=A.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
 while(e-->0)T=T.map((r,i)=>r.map((_,j)=>z(r.reduce((u,x,k)=>u+x*A[k][j],0n))));
 return T;
}
function val(a){let j=0;if(!a)return K;while(!(a&1n)){a>>=1n;j++;}return j;}
function smith(A){
 const n=A.length;A=A.map(r=>r.slice());const a=[];
 for(let h=0;h<n;h++){
  let s=K,b=h,c=h;
  for(let i=h;i<n;i++)for(let j=h;j<n;j++)if(val(A[i][j])<s){s=val(A[i][j]);b=i;c=j;}
  a.push(s);if(s===K)continue;
  [A[h],A[b]]=[A[b],A[h]];for(const r of A)[r[h],r[c]]=[r[c],r[h]];
  let u=A[h][h]>>BigInt(s),v=1n;
  for(let k=0;k<6;k++)v=z(v*(2n-u*v));
  for(let i=h+1;i<n;i++){const t=(A[i][h]>>BigInt(s))*v;for(let j=h;j<n;j++)A[i][j]=z(A[i][j]-t*A[h][j]);}
 }
 return a;
}
let seed=371921,rank=0,check=0;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed>>>8);};
for(let n=1;n<=8;n++)for(let t=0;t<90;t++){
 const F=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>z(2n*rand()+BigInt(i===j))));
 const S=(A,d)=>smith(A.map((r,i)=>r.map((x,j)=>z(x+BigInt(d)*BigInt(i===j)))));
 const e=S(F,-1),f=S(F,1),h=[...e,...f].filter(x=>x>1).map(x=>x+1);
 while(h.length<n)h.push(2);
 h.sort((a,b)=>a-b);
 for(const d of [1,2,3,4,6,8,10,12,16]){
  const v=val(BigInt(d));
  let want=v?h.map(x=>Math.min(K,x+v-1)):e, found=S(pow(F,d),-1);
  if(String(want)!==String(found))throw Error([n,d,want,found]);rank+=found.length;check++;
 }
}
return {check,rank};}
console.log(replay());
```
