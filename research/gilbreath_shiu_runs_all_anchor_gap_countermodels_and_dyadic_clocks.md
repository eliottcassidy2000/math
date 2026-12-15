# Opposite bounded-gap outcomes at every Pascal anchor, with the same prefix

Binary addition is over F₂. For a raw bit tape u and a spatial anchor a write
```
Q_a(t) = XOR of u[a+j] over all j that are submasks of t.
```
This is the raw-tape Pascal transform at a. A fixed folded row only shifts t, because the adjacent difference reduces to 1+S over F₂.

[Fermat’s prime aperiodicity](https://github.com/eliottcassidy2000/math/blob/1cce78b2ea3b9cdaca83153e28a532c9a343a1cb/research/gilbreath-pascal-eventual-period-and-prime-aperiodicity.md) uses Shiu’s two long-run properties. [Ramanujan’s single-anchor countermodels](https://github.com/eliottcassidy2000/math/commit/9656c6225913bf0c424d86f7880c6d7882008644) show these properties do not decide bounded gaps at one specified anchor. Here the separation is simultaneous at **all** anchors, with an arbitrary shared raw prefix.

## The two infinite extensions

For every finite binary prefix there are two extensions, both having arbitrarily long late runs of both raw colors:

* In the first, for each anchor a there are integers s_a and B_a, both powers of two with s_a<B_a, such that Q_a(B_a n+s_a)=1 for every n≥0. The parameters can depend on a. Thus every anchor has bounded odd-time gaps, even after any finite row shift.
* In the second, every anchor has arbitrarily long late zero blocks in Q_a. Every anchor still has infinitely many ones: its raw suffix has both types of long runs, so is not eventually periodic. Involutive binary Pascal transform preserves rationality and hence eventual periodicity in both directions.

For the positive extension, maintain an aligned finite prefix with length a multiple of the largest previously chosen B (start with B=1). Earlier markers at anchor a_i and powers s_i<B_i≤B were selected with a_i+s_i<B_i; they require
```
u[a_i+B_i n] XOR u[a_i+s_i+B_i n] = [n=0].
```
Any new constant B-block preserves all old requirements: each checked pair lies wholly in one aligned B_i-block, and each B_i divides B. The two bits of a newly filled pair coincide.

At stage a, first ensure u[a] is set using constant B-blocks. Choose a power of two s≥B with a+s beyond the current prefix. Fill the fresh B-block containing a+s with the opposite bit 1−u[a], and the intervening fresh blocks arbitrarily constant. Take a new power-of-two C greater than a+s and at least the new prefix length, fill to length C, and mark (a,s,C). Future extensions use constant C-blocks and eventually multiples of C. Thus this anchor's pair-XOR sequence is precisely the unit spike at n=0. By Lucas digit separation, Q_a(Cn+s) is the binary Pascal transform of that pair-XOR sequence, so it is identically 1. Append a full zero C-block and a full one C-block at the end of this stage, then replace B by C. This forces unbounded raw runs of both colors and preserves all prior markers. Iterate through all a.

For the negative extension, interleave longer and longer constant raw blocks of both colors with forced output blocks. At stage h, visit the first h anchors and impose a zero output block of length h at each anchor. If the current prefix ends just before M and a≤M, start at t=M−a. The last input u[a+t] has coefficient 1 and all other inputs are already fixed, so choose it to achieve the prescribed bit. Repeat for the next time and then the next anchor. Every fixed anchor is visited infinitely often.

The separation can be placed inside **already safe** integer wall models. For either parity tape and any chosen anchor, in the divided off-wall row set X_j=0 before the first parity 1 and X_j=2−u[a+j] thereafter (all zeros if there is no 1). Then X₀≤1 and the first off-wall fold has heights ≤1: at the first transition it is 0 next to 1 and later all entries are 1 or 2. Therefore a leading 1 in the un-divided row (1,2X₀,2X₁,…) stays 1 forever. The [supplied cap-six certificate criterion](https://github.com/eliottcassidy2000/math/commit/0b381982b3710c7322128f2e78e84edd1f646a1c) diagnoses opposite finite-certificate behavior for these safe models. Neither parity construction purports to be a consecutive-prime tape.

## An unconditional arithmetic consequence on every dyadic rail

Let u[j]=(p_j−1)/2 mod 2 for the consecutive odd primes, and take finitely many anchors a_i and fixed positive-row shifts d_i≥0. At a dyadic stride B consider any finite XOR
```
R(n) = XOR_i Q_(a_i)(Bn+d_i).
```
Binomial convolution, or (1+S)^B=1+S^B, gives R=T(V), where
```
V(j) = XOR_i ((1+S)^(d_i) u)[a_i+Bj].
```
On a homogeneous raw block long enough to cover the fixed offsets, V equals that raw color if the number of d_i=0 terms is odd, and zero otherwise. [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) supplies both color runs arbitrarily late and long.

Thus for odd count of zero-shift terms R is aperiodic and has infinitely many of both bits. In the even case R is either aperiodic or ultimately periodic with a **pure power-of-two least period**; in the latter case V is eventually zero. Indeed V has arbitrarily long late zero blocks, so if R were ultimately periodic then V=T(R) would be ultimately periodic and eventually zero. For finite support V ending at index j, its exact period after transform is the least dyadic power ≥j+1 (or 1 for the zero tape), by the triangular Pascal map on low binary digits. This extends the earlier [phase-dependent fixed-column law](https://github.com/eliottcassidy2000/math/blob/647b711d649f6e5ddf24a4f11fb83a3469013d57/research/gilbreath-correct-dyadic-wall-tick-and-block-phase.md) to a finite mixed bank and rules out an odd factor in any eventual clock on a single rail. It does not prove bounded gaps on a fixed actual-prime anchor.

For comparison, under fair independent input bits every fixed-anchor transform is again fair independent by the triangular bijection on each finite prefix. Thus almost surely every anchor has arbitrarily long zero blocks. The probability of avoiding all aligned length-L zero blocks in an N-tick window is (1−2^(-L))^floor(N/L). This is only a null-model benchmark, not a stochastic assertion about prime residues.

## Archive transfers

- [Rule 30 pointed Pascal face](https://github.com/eliottcassidy2000/math/blob/647b711d649f6e5ddf24a4f11fb83a3469013d57/01-canon/theorems/THM-3489-rule30-packed-restart-and-pointed-pascal-face.md): retain the marked high-order address even when rank statistics forget it. Here a two-point flagged rail witnesses every block; the nonlinear Rule 30 restart is not assumed.
- [October finite extraction and inverse clocks](https://github.com/eliottcassidy2000/math/blob/647b711d649f6e5ddf24a4f11fb83a3469013d57/05-knowledge/results/finite_extraction_and_inverse_clocks_20261017i.md): an addressable finite witness can coexist with opposite limiting behavior under unmarked extension. The synthetic extensions here make that boundary exact for every spatial anchor.
- [Rule 30 dyadic wrap atlas](https://github.com/eliottcassidy2000/math/blob/647b711d649f6e5ddf24a4f11fb83a3469013d57/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md): separate phase-specific wrap information from a bound on the whole orbit. The sparse programmed rails here certify a gap bound only on their own supplied tapes.

## Finite replay

The checker preserves every five-bit head and all earlier marked pair constraints after later anchor programming. This tests the constructions, not the use of Shiu.

~~~js
function pas(x,a,n){
 let h=0;for(let j=n;;j=(j-1)&n){h^=x[a+j];if(!j)return h;}
}
function positive(prefix,stages){
 let x=prefix.slice(),B=1,marks=[];
 function add(n,b){for(let j=0;j<n;j++)x.push(b);}
 for(let a=0;a<stages;a++){
  while(x.length<=a)add(B,0);
  let s=B;while(a+s<x.length)s*=2;
  const end=a+s,block=Math.floor(end/B)*B;
  while(x.length<block)add(B,0);
  add(B,1-x[a]);
  let C=B;while(C<x.length)C*=2;
  while(x.length<C)add(B,0);
  marks.push([a,s,C]);B=C;add(B,0);add(B,1);
 }
 return {x,marks};
}
function negative(prefix,stages){
 let x=prefix.slice(),marks=[];
 for(let h=1;h<=stages;h++){
  for(let j=0;j<h;j++) x.push(0);
  for(let j=0;j<h;j++) x.push(1);
  for(let a=0;a<h;a++){
   const start=x.length-a;
   for(let r=0;r<h;r++){x.push(0);x[x.length-1]=pas(x,a,start+r);}
   marks.push([a,start,h]);
  }
 }
 return {x,marks};
}
let checks=0;
for(let m=0;m<32;m++){
 const P=Array.from({length:5},(_,j)=>m>>j&1);
 const pos=positive(P,7),neg=negative(P,9);
 for(const x of [pos.x,neg.x])if(P.some((p,j)=>x[j]!==p))throw Error('prefix');
 for(const [a,s,B] of pos.marks)for(let j=0;a+s+B*j<pos.x.length;j++){
  if((pos.x[a+B*j]^pos.x[a+s+B*j])!==+(j===0))throw Error('particle');
  if(j<64&&pas(pos.x,a,B*j+s)!==1)throw Error('rail');
  checks++;
 }
 for(const [a,n,h] of neg.marks)for(let r=0;r<h;r++){
  if(pas(neg.x,a,n+r)!==0) throw Error('zero rail'); checks++;
 }
}
console.log({checks});
~~~
