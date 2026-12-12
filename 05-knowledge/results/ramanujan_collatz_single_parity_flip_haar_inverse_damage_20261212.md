# A single Collatz parity flip changes a positive density of inverse bits

In [Euclid's fair-tape Rule 30 inverse](https://github.com/eliottcassidy2000/math/commit/30a87d42516aa01f7d31662e64231f0e80cc5591), an isolated target flip has finite expected damage. The inverse shortcut-Collatz parity code does the opposite: condition on **any fixed parity prefix**, flip the next parity bit, and keep the Haar suffix identical. Almost surely the two inverse binary strings differ on a positive density of sites. The density is **1/3** when the prefix's affine carry is integral and **1/2+1/(2q²)** when its reduced carry denominator is q=3^h>1. Thus the equal-suffix condition is compatible with a large change in the inverse; the marked carry determines the exact rate.

## The exact two-branch reduction

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x on Z₂, with the measure-preserving parity bijection of [Bernstein and Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). Fix the common prefix of length j and let k be its number of ones. Label the two extensions by b=0,1. Their canonical source residues r_b are in [0,2^(j+1)); put t_b=T^(j+1)(r_b). Each branch is affine:
    T^(j+1)(r_b+2^(j+1)N_b)=t_b+3^(k+b)N_b.
A common suffix gives the same terminal 2-adic value, so the source tails satisfy
    N_0=3N_1+c,   c=(t_1−t_0)/3^k.
Here N_1 is Haar, by the parity bijection or the fact that the displayed terminal affine map is a Haar bijection. This compares the tails at the same binary locations, not merely their 2-adic distance. The low j bits of the source pair match and binary bit j differs; discarding these finite bits does not change density.

## Marginal probabilities and period

Write N=N_1. At tail bit i the bit of N itself cancels in the discrepancy, since its coefficient in 3N+c is odd. Put c_i=c mod 2^(i+1) in the standard range and u_i=(N mod 2^i)/2^i. The disagreement indicator is one exactly when 3u_i+c_i/2^i lies in an odd-numbered unit interval. For a uniform u on [0,1), this has probability
    f(t)=(1+min(t,2−t))/3,     0≤t≤2,
where t is the offset modulo 2. The interval [t,t+3] is the direct calculation. Replacing the continuous uniform law by the i-bit grid changes the probability by O(2^−i).

If c is integral, c_i/2^i tends to 0 or 2; both give 1/3. Otherwise write c=a/q in lowest terms, q=3^h. Then q c_i=a+2^(i+1)w_i, so w_i is the residue −a·2^(−i−1) modulo q, taken in [0,q) for all sufficiently large i. Hence c_i/2^i differs from 2w_i/q by O_c(2^−i). The powers of 2 visit all units modulo 3^h: the order doubles at 3 and grows by a factor of 3 at each lift, for example by v₃(4^(3^j)−1)=j+1. Since f is symmetric, the effective probability period is q/3 (negating w does not change it). The positive representatives up to sign satisfy
    Σ_{1≤w≤(q−1)/2, 3∤w} w = q²/12+1/4,
obtained by subtracting the multiples of three from the triangular sum. Averaging f(2w/q) therefore gives 1/2+1/(2q²).

## Almost-sure density, not only its expectation

For a fixed K, truncate u_i to its K leading bits (the K source digits immediately preceding tail bit i). At any fixed phase of the period, c_i/2^i converges to the offset just computed; for an integer carry use the one-phase limit. Bound the actual disagreement above and below using the step functions that mark whether a dyadic K-cell could, or must, belong to the odd-interval test with that offset. At boundary cells include both possibilities, so for sufficiently large i these bounds hold. Only a bounded number of cells meet the boundary, making the expectation gap O(2^−K). For each fixed phase and each bound, the overlapping K-bit windows can be split into finitely many disjoint arithmetic subsequences to which the ordinary strong law applies. Thus the empirical frequency is squeezed between the phase averages of the two bounds. Take K→∞ on the intersection of these probability-one sets to get the exact density above.

For a flip of the initial parity bit, c=2, so damage density is 1/3. After j≥1 initial ones, r_0=2^j−1 and r_1=2^(j+1)−1, giving c=(5·3^j−1)/(2·3^j) and reduced denominator 3^j. Every stated denominator type is realized, and these densities tend to 1/2 from above. This is a theorem for the affine inverse under Haar suffixes; it does not assert positive support for the [October Collatz injection atoms](https://github.com/eliottcassidy2000/math/blob/5e291040bb219c3ece7769be43118a1183fd18fa/05-knowledge/results/collatz_fourier_atom_positivity_20261005.md), or convergence of positive integer orbits.

The replay checks 64,770 literal paired itineraries, 1,785 digit-count identities, and eight complete carry-period averages.

```js
const m=(x,n)=>(x%n+n)%n;
function eg(a,b){if(!b)return [a,1,0];const [d,x,y]=eg(b,a%b);return [d,y,x-Math.floor(a/b)*y];}
const inv=(a,b)=>m(eg(a,b)[1],b);
function path(x,j){let key=0;for(let t=0;t<j;t++){const b=x%2;key+=b*2**t;x=(b?3*x+1:x)/2;}return [key,x];}
function test(){
 let literal=0,counts=0,periods=0;
 for(let j=0;j<=7;j++){
  const K=2**(j+1),pairs=Array.from({length:K/2},()=>[]);
  for(let r=0;r<K;r++){const [key,t]=path(r,j+1);pairs[key%(K/2)][key>>(j)]=[r,t];}
  for(let key=0;key<pairs.length;key++){
   const [[r0,t0],[r1,t1]]=pairs[key],k=key.toString(2).replaceAll("0","").length,den=3**k,num=t1-t0;
   for(let i=0;i<=6;i++){
    const L=2**i,M=2*L,c=m(num*inv(den,M),M);let observed=0,count=0;
    const phi=n=>n>=L;
    for(let n=0;n<M;n++){
     const v=m(3*n+c,M),a=r1+K*n,b=r0+K*v;
     const [e,h]=path(a,j+1+i+1),[f,g]=path(b,j+1+i+1);
     if((e^f)!==2**j)throw Error("literal parity flip");
     observed+=Number(phi(n)!==phi(v));literal++;
    }
    for(let n=0;n<L;n++)count+=Number(phi(m(3*n+c,M)));
    if(observed!==2*count)throw Error("single-bit count");
    counts++;
   }
  }
 }
 for(let h=1;h<=8;h++){
  const q=3**h,period=q/3;let a=1,S=0;
  for(let j=0;j<period;j++){S+=q+2*Math.min(a,q-a);a=2*a%q;}
  if(2*S*q!==3*period*(q*q+1))throw Error("period average");periods++;
 }
 return {literal,counts,periods};
}
console.log(test());
```
