# A two-sided binary plateau with one tall exterior has an exact counter fiber

[Cauchy's shifted Pascal seam](https://github.com/eliottcassidy2000/math/blob/2b268bff9b0e75c306ea7268d6596b438cedeee2/research/cauchy-gilbreath-two-sided-binary-plateau-pascal-seam.md) solves the two-sided plateau when both exterior heights are at most the plateau height h. [Littlewood's facing counter](https://github.com/eliottcassidy2000/math/blob/6ea2fe569cdd16f3c63202221cc8984b652392e8/research/littlewood-gilbreath-binary-plateau-prefix-counter.md) gives the general one-sided fold at a taller exterior. Combining the recursions in the *left live-bit coordinates* gives an exact support without enumerating all 2^n source tapes.

Let the input be `(z | h b_0,...,h b_(n−1) | w)`, with z≥0, 0≤w≤h and b binary. Write F(u)=|u−h| and let A_i be the subset-zeta transform of b on indices i<n. Put K=Σ A_i and Q=XOR of those A_i for which i is a proper submask of n (i=0 is included). The apex is exactly
```
|F^K(z) − F^Q(w)|.
```
Indeed the two exteriors evolve independently until the final comparison. The left count is K. The right count's parity in the original b basis is Σ_{j<n} binom(n,j)b_j mod 2 by the reversed hockey-stick identity. The subset-zeta transform on a finite prefix is its own inverse over F2, so in A coordinates the coefficient of A_i is the number of j with i⊆j⊂n. This is 2^(popcount(n)−popcount(i))−1 for a proper submask and zero otherwise. Only that parity matters at the right exterior, since w lies in [0,h]. The full left count, not just its parity, matters while the tall exterior is still descending.

## Exact support over an unknown binary plateau

Let s=2^popcount(n)−1. At fixed K, the possible values of Q are exactly the parities of the integers i in
```
max(0,K−(n−s)) ≤ i ≤ min(K,s).
```
For a particular i the number of source tapes is binom(s,i)·binom(n−s,K−i). This follows because unrestricted b gives every A exactly once. In particular:
* When n=2^m−1, Q=K mod 2. The apex is |F^K(z)−F^K(w)|. It is nonincreasing as K increases, since F is 1-Lipschitz. After K reaches floor(z/h), if z≥h, both values are in [0,h] and their shared reflections preserve the distance.
* Otherwise 0<s<n. Every strictly intermediate K admits both right reflections. At K=0 the right bit is zero; at K=n it is one. The exact support is obtained by these two affine descent branches before the left exterior enters [0,h], followed by at most two values after entry. No assumption on a random distribution of bits is needed.

For partial input information a known lower bound on K therefore certifies cooling for the dyadic-minus-one plateau, without reconstructing the plateau's phase or following the eventual owner. For general n the two reflection branches must both be checked unless another mark fixes Q.

## Actual prime example and the limit of one counter

At consecutive primes 241,251,257,263,269,271, the normalized tape is `(5 | 3,3,3 | 1)`. The left counter is 1, and the final height is 0, not the phase-blind distance 4. Thus the dyadic-minus-one seam need not erase the plateau once one exterior is outside [0,h]. The only reason it erases the plateau in the earlier low-exterior model is that simultaneous reflections preserve distance.

Two tall exteriors genuinely need more information. At h=3, z=w=12, the plateau masks (0,1,0) and (0,0,1) both give left count 1 and right-count parity 1, but right counts 1 and 3 respectively. Their apex values are 0 and 6. This is a height statement, not a proof of named provenance or of the infinite Gilbreath wall.

## Replay

98,112 tests across plateau heights, masks and exterior values, plus direct primality and the two-tall-exterior witness.

```js
function f(a){while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
function fold(h,z,k){const q=Math.floor(z/h),r=z%h;return k<q?z-k*h:((k-q)&1?h-r:r);}
function ctr(b){let a=b.slice();for(let j=1;j<a.length;j<<=1)for(let i=0;i<a.length;i++)if(i&j)a[i]^=a[i^j];return a}
let checks=0;
for(const h of [2,3,5,8])for(let n=1;n<=9;n++)for(let m=0;m<1<<n;m++){
 const b=Array.from({length:n},(_,i)=>m>>i&1),A=ctr(b),L=A.reduce((x,y)=>x+y,0),R=ctr(b.slice().reverse()).reduce((x,y)=>x+y,0);
 let Q=0;for(let i=0;i<n;i++)if((i&n)===i)Q^=A[i];if(Q!==(R&1))throw Error([h,n,m,L,R,Q]);
 for(const z of [1,h-1,h,h+1,2*h,4*h+1])for(const w of [0,1,h-1,h]){
 const a=f([z,...b.map(x=>h*x),w]),c=Math.abs(fold(h,z,L)-fold(h,w,Q));
 if(a!==c)throw Error([n,b,z,w,a,c]);checks++;
 }}
if(checks!==98112)throw Error(checks);
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
const P=Array.from({length:31},(_,i)=>241+i).filter(prime);if(P.join()!=="241,251,257,263,269,271")throw Error(P);
const A=P.slice(1).map((x,i)=>(x-P[i])/2);if(A.join()!=="5,3,3,3,1"||f(A)!==0)throw Error(A);
if(f([12,0,3,0,12])!==0||f([12,0,0,3,12])!==6)throw Error("two high");

```
