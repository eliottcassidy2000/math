# Periodic free turns cannot pay unlimited prime-wall rank

The [one-atom turn cancellation](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md) counts free odd corners. It could still be paid by one very long alternating staircase. This is impossible: **an arbitrarily long consecutive alternating cluster of free odd corners costs rank at most 12**, not rank proportional to its length. More generally, periodically patterned directions on an odd run have a bounded rank cost depending only on the period. This is a restriction on a prospective first failure, not its exclusion.

## Alternating turns have a ternary denominator

After cancellation, a turn at age m contributes C_m(i)=binom(i−L_m−1,m−1) mod 2. Start a cluster at age m and arrange by reflection that the first intervening step is left. For 2n consecutive turns their sum is, with x=i−L_m−1,
```
Σ_(j=0)^(2n−1) binom(x+ceil(j/2),m+j−1)
 = Σ_(k=0)^(n−1) binom(x+k,m+2k).
```
The paired identity is Pascal. Put D=m+2n−2. As a coefficient of the common formal variable z, this expression is
```
[z^D] (1+z)^x ((1+z)^n+z^(2n))/(1+z+z²)
 = A_D(x+n) + A_(m−2)(x),
A_d(u) := [z^d] (1+z)^u/(1+z+z²).
```
The negative-index coefficient is zero. One more unpaired turn costs only one ordinary Pascal atom. Thus the third-root recurrence is a genuine consequence of alternating the two directions, not a numerological period count.

## Rank bound on the physical rectangle

Take a low width P that is a power of two and rows of stride P or 2P. More generally let Q(z) have degree b, constant term 1, and Q(1)≠0; define A_d with denominator Q. For u=Ph+ℓ, 0≤ℓ<P, Lucas gives
```
A_(Pj+r)(u) = Σ_(k=0)^j binom(h,k) A_(P(j−k)+r)(ℓ).
```
For k<j the coefficient index exceeds deg((1+z)^ℓ). Divide that polynomial by Q: the polynomial quotient contributes zero there, and the tail depends linearly only on the b-dimensional remainder. The one k=j term is a single high factor and a single low factor.

For two shifted arguments of the same physical coordinate, jointly split the columns at their at most two low-digit borrow cuts. On any one of the at most three regions, the two remainders both factor through the **same** b-dimensional vector (1+z)^column mod Q: the two shifts are fixed multipliers there. Negative shifts are valid because 1+z is a unit modulo Q. Thus all tail terms from both coefficients together cost at most 3b rank. Their two exceptional terms each split at most once and cost at most four more in total. The sum therefore has rank at most **3b+4**, and this bound survives any projection on the high coordinate. For the ternary denominator b=2 this gives ten for an even cluster and twelve for an odd cluster.

The same computation works for any repeated direction word of period p containing a left steps, 0<a<p. Each residue class of turns contributes a progression binom(x+ak,m+pk−1) whose denominator is z^p+(1+z)^a. Its degree is p and its value at z=1 is 1. Each of at most p classes costs at most 3p+4 in rank, regardless of how many periods occur. Exterior odd-run endpoint atoms are still paid separately. This quantifies why a long but simple repeated route is not enough.

## A consequence inside the actual terminal collar

Use the [projected terminal rank at age 16,777,215](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md): at least 6,144 remain after projecting early terms away. The terminal subpath loss L is at most 735 under the published cap. If F tolls are odd, there are at most floor(F/2)+1 odd runs, so their exterior atoms cost at most 4 floor(F/2)+4 rank. At most L−F+ceil(F/2) active turns are costly; each costs at most two rank. The combined exterior and costly rank is therefore ≤3L+4. The balance must come from **maximal consecutive clusters of free odd turns**. Each such cluster costs at most 12 by the calculation above. Thus the number of clusters strictly after the depth cut is at least
```
ceil((6144−3·735−4)/12) = 328.
```
Each pair of successive clusters must be separated by a straight step, a toll, or a parity break. So neither 1,968 turns packed into one alternating staircase nor any bounded collection of long alternating staircases can supply the needed relation geometry.

## Exact identity replay

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(x,k){
 let v=0;for(let i=0;i<=k;i++)if((k-i)%3!==2)v^=b(x,i);return v;
}
for(let m=1;m<=15;m++)for(let n=1;n<=12;n++)for(let x=-35;x<=35;x++){
 let v=0;for(let j=0;j<2*n;j++)v^=b(x+Math.ceil(j/2),m+j-1);
 if(v!==(A(x+n,m+2*n-2)^A(x,m-2)))throw Error(JSON.stringify([m,n,x]));
}
```

Archive transfers: the [odd-part Rule 90 clock](https://github.com/eliottcassidy2000/math/blob/4fc9ea9cbb2bf5331aa1db2f567402ab28eb4f50/research/gilbreath-power-of-two-phase-obstruction-and-odd-part-law.md) for the third-root denominator, the [Pythagorean ternary marked-address atlas](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) for separating periodic branches from carries, and the [Mac Lane comparison](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) for composing signed seams before charging rank. The remaining obstacle is an arithmetic exclusion of many distinct late clusters on the actual prime-2 boundary, not another finite recurrence identity.
