# Petersen augmentation: all clock primes and the integer term frontier

This sharpens [Riemann's cap-four obstruction](https://github.com/eliottcassidy2000/math/blob/ba0bce86fa6f1ba398442f31265b61a340599178/research/riemann-petersen-cyclotomic-augmentation-sharp-cap-four.md). At the prime over q in Z[zeta_q], every signed monomial has residue +1 or −1. Only the integer augmentation at each vertex is relevant to this one residue test. The minimum cap on signed terms per vertex, to have total algebraic charge zero and every bond nonzero at the ramified place, is exactly

| clock prime q | least cap |
|---|---:|
| 2,3,5,7 | impossible |
| 11,13,17,19 | 2 |
| 23,29 | 3 |
| q>=31 | 4 |

Allow repeated monomials; no all-place unit condition is part of the table.

At the first four primes the scalar charge itself is impossible ([Petersen's exact local dimensions](https://github.com/eliottcassidy2000/math/blob/f86a015ae15b6d5651b07163310541106a5b1fa0/research/petersen-small-characteristic-charge-exact-five-and-three.md)). When 10<q<=30, place all q distinct roots once each among the ten vertices in nearly equal nonempty piles, each of size ceil(q/10) or one smaller. Their algebraic total is zero and the number in every proper nonempty union is strictly between zero and q. If the cap is smaller, the entire augmentation has magnitude less than q and must balance over Z; cap at most three cannot pass by Riemann. When q>=31 the same integer-balance argument excludes cap three. The known integer cap-four witness works over the ramified residue field for every q>=31: reducing modulo q cannot erase a nonzero bond sum since the smaller shore has at most five vertices, so its magnitude is at most 20. Its ten charges can simply be integer constants written as sums of repeated roots of exponent zero.

## Cap versus total number of terms, without wraparound

For a balanced integer charge let S be its positive mass, equal to its negative mass. In the augmentation model the minimum total signed terms is 2S, obtained by writing each charge with no canceling pairs. The exact frontier is:

| cap | least S | number of minimizing labeled charges, up to overall sign |
|---|---:|---:|
| 3 or less | none | 0 |
| 4 | 17 | 60 |
| 5,6 | 15 | 90 |
| 7 | 14 | 180 |
| 8 | 14 | 240 |
| 9 and above | 9 | 10 |

In particular the cap-four cost is 34 terms, while the only unrestricted minima are a charge −9 at one site and +1 at the others, or their negatives. This table is about integer augmentations: for any bound below a fixed q on total absolute weight it also excludes modular wraparound in balance. It does not promise that any optimum passes at another residue place. Compare the [five-spoke lift](https://github.com/eliottcassidy2000/math/blob/7f733c5691edaa91b360e52a66ed0c2e0b35fe1f/research/petersen-charge-single-spoke-ternary-binary-seven-pairs.md), the [signed-pair unit recipe](https://github.com/eliottcassidy2000/math/blob/571f431d451f5a5c31376ac43f5b4c757d0d0d1a/research/petersen-unramified-at-every-residue-charge-number-field.md), and the [integral polynomial degree theorem](https://github.com/eliottcassidy2000/math/blob/678dbdbaeefa8d63db427d135729f46bbf31b9be/research/riemann-graphic-charge-local-global-primitive-polynomial-crt.md) for three different constraints on the same graph.

## Exact replay

```js
const N=Array(10).fill(0);
function edge(i,j){N[i]|=1<<j;N[j]|=1<<i}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i,i+5);edge(i+5,5+(i+2)%5)}
function conn(m){let s=0,q=m&-m;while(q){
 const j=31-Math.clz32(q);s|=1<<j;q=(q|N[j])&m&~s
}return s===m}
const E=Array.from({length:9},()=>[]);
for(let m=1;m<512;m++)if(conn(m)&&conn(1023^m))
 E[31-Math.clz32(m)].push(Array.from({length:9},(_,j)=>j).filter(j=>m>>j&1));
function run(C,limit){
 let S=limit,count=0,z=[];
 function dfs(i,pos,neg){
  if(pos>S||neg>S||2*S-pos-neg<10-i)return;
  if(i===9){
   const d=pos-neg;if(!d||Math.abs(d)>C)return;
   const v=Math.max(pos,neg);
   if(v<S){S=v;count=0}
   count++;return;
  }
  for(let a=Math.max(-C,neg-S);a<=Math.min(C,S-pos);a++){
   if(!a||(!i&&a<0))continue;
   z[i]=a;
   if(E[i].some(m=>m.reduce((u,j)=>u+z[j],0)===0))continue;
   dfs(i+1,pos+Math.max(a,0),neg+Math.max(-a,0));
  }
 }
 dfs(0,0,0);return [S,count].join();
}
for(const [C,S,k] of [[3,17,0],[4,17,60],[5,15,90],[6,15,90],[7,14,180],[8,14,240],[9,9,10],[Infinity,9,10]])
 if(run(C,S)!==[S,k].join())throw Error(C);
```
