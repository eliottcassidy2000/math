# A logarithmic local denominator for unmarked deletion sections

Let V_m be the integral lattice of unmarked switching classes of m-vertex skew gain boards, D_r the positive deletion-depth maps, and C the sum of insertions of a zero-internal-gain clone at each existing vertex. The palette may be binary or odd-prime. The [clone commutator](https://github.com/eliottcassidy2000/math/commit/8a6f7d086dfcce1d116458cd92db0aec680e0706) and [integral divided clone powers](https://app.slack.com/archives/C0CR5PHT4LR/p1797012322525919) give an exact rational right inverse of one deletion with uniformly bounded denominators:

    lcm(1,2,...,2m) · V_m lies in D_1 V_(m+1), for every m≥1.

In particular the largest p-exponent of the one-deletion cokernel is at most floor(log_p(2m)), even at the gauge prime. This upper bound is attained for infinitely many m at every p (take m+1=p^a). The bound is about the actual unmarked lattice, not a natural star law, and does not assert saturation of the stacked deck.

## A telescoping section

Write V_m=Z·Z_m ⊕ W_m, where Z_m is the all-zero class and W_m is the kernel of the coefficient-sum augmentation. Deletion and cloning preserve the zero-augmentation subgroups in appropriate degrees. The divided clone power C^[j] is integral: in any representative group the new vertices by their original ancestor. For a fixed distribution of j extra copies over the original vertices, the multinomial interleaving count times the product of factorials of the individual additions is j!. Hence this operator counts multiplicity distributions, with no averaging.

For x of degree k, repeated use of [D_1,C]=2k and division of the history multiplicity yields

    D_1 C^[h] x = C^[h] D_1 x + (2k+h−1) C^[h−1] x.

On W_m take

    R_m = sum_(0≤r<m) a_r C^[r+1] D_r,
    a_r = (−1)^r / (2m binom(2m−1,r)).

Indeed D_1 D_r=(r+1)D_(r+1), and the coefficient of C^[r]D_r in D_1 R_m is (2m−r)a_r+r a_(r−1)=0 for r≥1. At r=0 the coefficient is 1. The terminal term vanishes because D_m W_m=0. Thus D_1 R_m=id on W_m. On the zero strand send Z_m to Z_(m+1)/(m+1), whose denominator also divides the stated lcm.

For every p let a=floor(log_p(2m)) and b=v_p(2m). In adding r and 2m−1−r there are no carries at the first b places, whose sum digits are all p−1. There are at most a−b remaining carries. Kummer's binomial valuation identity proves every coefficient denominator divides the lcm. In fact the displayed family of denominators with r<m has that exact lcm: when b<a, choosing r=p^a−1 produces exactly a−b carries, and one can replace r by its symmetric partner if r≥m. When b=a the leading coefficient already has p-adic denominator p^a. This statement about the formula does not mean every actual section needs the full lcm.

For sharpness of the cokernel bound at m+1=p^a, augment the image of D_1. Every column has coefficient sum m+1, so the cokernel surjects onto Z/(m+1). The upper bound matches this lower bound at p. At input order eight the actual dyadic Smith spectrum from the [prior replay](https://github.com/eliottcassidy2000/math/commit/74e12a42901ce70acb91fbe9b2c23f42ee4ff029) contains an order-eight factor, as predicted.

## Exact index of the entire clone-coordinate lattice

This adds the global counterpart to [Euclid's two primitive-layer indices](https://github.com/eliottcassidy2000/math/commit/b0cf39b93d7ef15de65515ced89090a42b004de5). Put A_k=rank V_k, K_k=ker(D_1:V_k→V_(k−1)) for k≥1 and S_n=Z·Z_n + sum_(1≤k≤n) C^[n−k]K_k. All strands are rationally independent after adjoining the zero strand: induct on n by D_1, whose scales at degree n are n for Z_n and n+k−1 for the k-strand if k<n; its kernel is exactly K_n. Since one deletion is surjective over Q by the section, rank K_k=A_k−A_(k−1), and S_n has full rank.

Write a_n=[V_n:S_n], b_n=[V_(n−1):D_1V_n]. Then the complete index is determined by the one-depth Smith data:

    a_n b_n = a_(n−1) · n · product_(1≤k<n)(n+k−1)^(A_k−A_(k−1)).

Indeed [D_1V_n:D_1S_n]=a_n since S_n contains K_n. The other evaluation of [V_(n−1):D_1S_n] uses the direct sum strands in S_(n−1). This recurrence does not presume that any stacked bank is saturated. Using the native Smith calculations gives v_2(a_n), n=1,...,8, equal to 0,0,0,0,3,7,22,54, and v_3(a_n), n=1,...,7, equal to 0,0,0,1,1,4,110. These indices measure the whole clone lattice, not the torsion of the deck map.

## Replay

Checks the exact lcm and cancellation coefficients through m=300, then evaluates the index recurrence with the finite single-deletion Smith inputs.

```js
function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
 let L=1n,k=0;
 for(let m=1n;m<=300n;m++){
  L=lcm(lcm(L,2n*m-1n),2n*m);
  let C=1n,den=1n,last=L/(2n*m);let max=1n;
  for(let r=0n;r<m;r++){
   const d=2n*m*C;if(L%d)throw Error([m,r,d]);
   const u=(r%2n?-1n:1n)*L/d;
   if(r===0n?u*(2n*m)!==L:u*(2n*m-r)+r*last!==0n)throw Error("telescoping");
   den=lcm(den,d);last=u;
   C=C*(2n*m-1n-r)/(r+1n);k++;
  }
  if(den!==L)throw Error("denominator");
 }
 const input={2:[[1,1,0],[2,1,1],[3,2,0],[4,3,3],[5,7,0],[6,16,4],[7,54,4],[8,243,18]],3:[[1,1,0],[2,1,0],[3,2,1],[4,4,0],[5,14,0],[6,120,2],[7,3222,2]]};
 const out={};
 for(let p of [2,3]){const v=x=>{let t=0;while(x%p===0){x/=p;t++;}return t};let A=[1],index=0;out[p]=[];
  for(let [n,a,c] of input[p]){let step=v(n);for(let j=1;j<n;j++)step+=(A[j]-A[j-1])*v(n+j-1);A.push(a);index+=step-c;out[p].push(index)}
 }
 if(out[2].at(-1)!==54||out[3].at(-1)!==110)throw Error("indices");
 return {checks:k,out};
}
console.log(replay());
```
