# Strict signs alone pin most tested terminal primes, even after erasing every tie

**One movable label, fixed earlier prefix.** The complete-sign radius in [Ramanujan's result](https://github.com/eliottcassidy2000/math/blob/d228fb180727e70cce985ed14d72633f85e7f2c7/research/ramanujan_gilbreath_last_prime_full_sign_rigidity_20261215.md) vanishes at the first reported tie. Here *erase the constraint* at every true tie; an alternative can put either sign or a tie there. At every truly nonzero comparison, require its original nonzero sign. The remaining test is still an exact radius, and on the prefixes tested it is as strong as keeping the ties. There is no assertion of an eventual law.

## The exact two-sided formula

On the rightmost path write x_(i+1)=|x_i−A_i|, where x_0 is the true terminal label and all A_i are fixed by the preceding prefix. Perturb that label by δ or −δ, with δ a positive integer. Set ε_0=+1 for the upward test and −1 for the downward test. The candidate on row i has the value x_i+ε_i δ while it satisfies the retained signs, by the following recurrence.

- If x_i=A_i, there is no sign condition. The candidate output is |ε_i δ|=δ, so set ε_(i+1)=+1: the omitted tie **resets the orientation** and adds no upper bound.
- Otherwise set ε_(i+1)=sign(x_i−A_i)ε_i. The condition for the original strict sign is exactly x_(i+1)+ε_(i+1)δ>0. A negative ε_(i+1) imposes δ≤x_(i+1)−1; a positive one imposes no restriction.

Take the minimum over all bounds, separately in each direction. If a candidate tie is allowed even at a retained positive or negative mark (but not the opposite strict sign), replace x_(i+1)−1 by x_(i+1). Also enforce x_0−δ>the preceding label for downward changes if the tape must remain increasing. If the initial labels must match modulo M, require δ≡0 mod M. That is also sufficient for *all* array residues to match, because even at the erased tie the new cell differs by +δ. This is simpler than the [general interval transport on a chain](https://github.com/eliottcassidy2000/math/blob/b40daee0e2d7f2c2fdcfaabfb1ab3151e8e665b4/research/witt-one-unwatched-ray-succinct-joint-height-algorithm.md): the erased constraint occurs precisely at the old fold's zero, so the two possible orientations merge immediately at +δ.

## Consecutive-prime replay and a prime-labelled negative control

For the 19,999 actual endpoints of zero-based indices 2–20,000 (last 224743), the downward strict radius is always zero. The upward strict radius is zero at 19,997 endpoints and unbounded only at 5 and 11. The earlier [full-sign tie census](https://github.com/eliottcassidy2000/math/blob/25d1c86d18d15d0dce09e6fa5d17336c09db68e2/research/gilbreath_actual_terminal_prime_first_tie_pins_full_signs_20261215.md) did not imply this: a tie no longer rules out anything directly in the new test. For the zero upward radii in this range, the *final* nonzero wall comparison supplies the zero bound. Before it, all the affected outputs are even, so a positive contracting output is at least two. Thus the pivotal statistic is the orientation of the last affine branch, not simply whether a tie occurred. This uses the observed wall value 1; it is not a method for deducing that value at a new depth.

This agreement of the two observers is not universal even if **all labels are prime** and the true wall stays 1. The following prime-labelled tape starts with the actual consecutive primes through 17 and later skips primes:
```
2,3,5,7,11,13,17,23,31,37,47,71,89,137,239,409,467,521,593,647
```
Its only tie on the affected path is at row 3, and its upward strict radius *after erasing ties* is 13. Replacing 647 by the prime 653 preserves every retained nonzero comparison sign and the entire mod-6 triangle, but changes the last wall value from 1 to 7. Only the erased tie becomes nonzero. Both terminal labels really are prime; the tape is not consecutive. This separates the tie-erasure hypothesis from passing any finite wheel.

## Erase the apex sign as well

Stop the radius calculation one fold before the apex: the upward radius is then 1 at 19,996 endpoints and unbounded at exactly 5, 7, and 11. Since a different odd label must move by at least 2, all other endpoints are still locked against upward odd replacements. In all these locked cases the decisive pre-apex observation is a contracting output of height 2. The variant records `rp` immediately before the `i===n` update below. Removing the apex sign is important: the statement no longer uses the sign of the very comparison being checked. It still assumes the earlier labels and the true nonzero interior sign observations, not just an analytic bound for their distribution.

## Reproduce the prime census

```js
const N=330000,L=20000,B=new Uint8Array(N+1),P=[];
for(let i=2;i<=N;i++)if(!B[i]){P.push(i);for(let j=i*i;j<=N;j+=i)B[j]=1;}
const A=new Int32Array(L+1),up={},down={};
for(let n=0;n<=L;n++){
  let x=P[n],prev=A[0],ep=1,em=-1,rp=Infinity,rm=Infinity;A[0]=x;
  for(let i=1;i<=n;i++){
    const d=x-prev,old=A[i];x=Math.abs(d);A[i]=x;prev=old;
    if(!d)ep=em=1;
    else{
      ep*=Math.sign(d);em*=Math.sign(d);
      if(ep<0)rp=Math.min(rp,x-1);
      if(em<0)rm=Math.min(rm,x-1);
    }
  }
  if(n>=2){up[rp]=(up[rp]||0)+1;down[rm]=(down[rm]||0)+1;}
}
console.log(P[L],up,down);
```
