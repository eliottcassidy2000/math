# A Chan–Pak path transfer realizes both integer Rule 90 lifts

The [strong tournament return-arc construction](https://github.com/eliottcassidy2000/math/blob/fbdc82fb6d2e6e8f1d9cae055e3dc1607d4216fa/research/ramanujan_chan_pak_strong_tournament_path_parity_trade.md) and the [exact signed Lucas folds](https://github.com/eliottcassidy2000/math/blob/64d827cea680c365ce0ee128082c24e6f6928c95/research/ramanujan_gilbreath_exact_fold_sparsity_signed_lucas_all_depths.md) share an integer transfer, not just the mod-2 mask. Its cyclic rank detects which of two dyadic lifts one has, and the direction of the rank difference reverses between two clocks.

Use the A/B five-vertex blocks and one return arc of the first construction. Give a local outdegree rise in block i weight w_i and mark use of the return with a second indeterminate Y. The blocks, their order and the return are intrinsic to the strong tournament by the disjoint score bands in that construction. In the channel not using the return, the parity-bank difference is exactly
`4^s X^(Σw_i) product_i(1−X^w_i)`
for s blocks. Indeed the expansion selecting each A or B alternately factors into local differences; each local difference is 4X^w_i(1−X^w_i). In the other channel the unshifted factors are 6(1−X^w_i)(2+3X^w_i). Ordinary Hamilton-path counts forget both marks and remain equal inside each fixed block-count family. The normalization for comparison is exact over the integers: remove the monomial and divide by 4^s **before** reduction. In particular it is not permissible to divide the unnormalized histogram by 4^s in characteristic 2. The no-return channel realizes, up to global sign, the unrestricted scalar fold stencil at depth d by taking the distinct powers of two in d; at dyadic depth d≥2 it instead realizes the increasing-label minimum stencil with two identical weights d/2.

## All cyclic ranks of the normalized transfer

On a clock of length m over F_p the normalized transfer is multiplication by P=product_i(1−X^w_i) in F_p[X]/(X^m−1). Its nullity is degree gcd(P,X^m−1), because if G is the gcd then the kernel consists of exactly the multiples of (X^m−1)/G. Write m=p^v u, p∤u; each root of X^u−1 has multiplicity p^v in the clock. All weights here are powers of two, repetition allowed.

* For p=2, P is a unit times (X−1)^(Σw_i), so nullity is min(2^v,Σw_i).
* For p odd, a primitive 2^h-root has multiplicity c_h=#{i:2^h divides w_i}, while roots with non-dyadic order never occur in P. Nullity is sum over 2^h dividing u of φ(2^h) min(p^v,c_h), with φ(1)=1. Counting roots over an algebraic closure gives the same polynomial degree over F_p.

**A reversal.** At dyadic depth D=2^a, compare P=1−X^D with Q=(1−X^(D/2))². In characteristic 2 their transfers are identical at every clock length. At m=D in any odd characteristic, P has rank 0 and Q has rank D/2. On the clock m=p for p odd, P has rank p−1 and Q rank p−2: the ordering reverses. For example at depth 8 over F_3 the respective ranks are (0,4) on the 8-clock and (2,1) on the 3-clock. This is an integer marked-midpoint effect, not an effect visible in either ordinary Hamilton-path counts or mod-2 Rule 90. The odd-prime Smith factors in [dyadic Young masks](https://github.com/eliottcassidy2000/math/blob/5bd2703a960c7b007fd2e206fd06feb589584e75/research/fermat_pascal_mobius_disk_angle_and_young_odd_torsion_20261214.md) are another warning about the same loss, but belong to a distinct, unweighted matrix presentation.

Over the finite ring the rank is an exact kernel/cokernel count, and powers at p distinguish reduced from thick root multiplicity. This is not an absolute shtuka: the marked transfer does not supply descent or a global Frobenius action on a geometric object. It also does not settle the ordinary Chan–Pak conjecture or prime-wall bounds.

Replay: 9,010 cyclic convolution ranks by direct Gaussian elimination, including both dyadic lifts.

```js

const mod=(x,p)=>(x%p+p)%p;
function rank(a,p){
 let k=0;const N=a.length;
 for(let j=0;j<N;j++){
  let i=k;while(i<N&&!a[i][j])i++;if(i===N)continue;
  [a[i],a[k]]=[a[k],a[i]];let inv=1;while(mod(inv*a[k][j],p)!==1)inv++;
  for(let t=j;t<N;t++)a[k][t]=mod(a[k][t]*inv,p);
  for(let t=k+1;t<N;t++)if(a[t][j]){
   const c=a[t][j];for(let q=j;q<N;q++)a[t][q]=mod(a[t][q]-c*a[k][q],p);
  }k++;
 }
 return k;
}
function actual(w,m,p){
 let a=Array(m).fill(0);a[0]=1;
 for(let t of w)a=a.map((v,j)=>mod(v-a[mod(j-t,m)],p));
 return rank(Array.from({length:m},(_,i)=>a.map((_,j)=>a[mod(i-j,m)])),p);
}
function theorem(w,m,p){
 let q=1,u=m;while(u%p===0){q*=p;u/=p;}
 if(p===2)return m-Math.min(q,w.reduce((a,b)=>a+b,0));
 let x=0;for(let r=1;u%r===0;r*=2)x+=(r===1?1:r/2)*Math.min(q,w.filter(t=>t%r===0).length);
 return m-x;
}
let n=0;
for(let p of [2,3,5,7,11])for(let m=1;m<=34;m++)for(let d=1;d<=48;d++){
 let w=[];for(let b=1;b<=d;b*=2)if(d&b)w.push(b);
 if(actual(w,m,p)!==theorem(w,m,p))throw Error("Lucas");
 if(w.length===1&&d>=2){
  let z=[d/2,d/2];if(actual(z,m,p)!==theorem(z,m,p))throw Error("midpoint");n++;
 }n++;
}
console.log(n);

```
