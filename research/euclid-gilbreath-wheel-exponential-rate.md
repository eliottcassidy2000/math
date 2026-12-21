# The exact exponential rate of the shared Gilbreath wheel

In the [fixed-total inner-product gadget](euclid-gilbreath-inner-product-prime-wheel-dilation.md), the minimal shared-phase dilation W_n satisfies

    log W_n = (145/12 + o(1)) n

along the allowed powers of two. This is the cost across the whole synthetic family with one public wheel phase; the separate arithmetic-progression obstruction for a single actual prime tape is unchanged. The [atlas staircase gcd card](https://github.com/eliottcassidy2000/abstract-structures/blob/6f1cf1a691110f6d3b318f543ec6b4cbcaba3ac1/abstract-concepts/gilbreath-staircase-divisor-certificate.md) keeps a gcd along a path. The new calculation keeps full residue coverage along a different staircase, the half-gap offset set of this gadget.

## The exact 19 lanes

Let O={0,1,3,5,6,7,8,10,11,12,13,15,16,18,20,21,23,25,28}, and B={0,3,5,8}. The old union U_n is exactly the disjoint union of lanes o+30j, j=0,...,L_o−1, for o in O. Start every L_o at n. For o=b+10r with b in B and r in {0,1,2}, add floor((n+2−r)/3). Finally add one to the lanes o=10(n mod 3) and o=10(n mod 3)+3. Indeed the padding splits by its index modulo three and immediately extends those old lanes. The endpoint 30 of the initial packet shares the 0 lane and is already covered. The last two markers extend two lanes by one.

Modulo a prime p>30 with p≡a mod30, multiply by the inverse of 30. Lane o becomes an interval of L_o integer steps starting at s_o=(t_o p+o)/30, with t_o=−o a^(−1) mod 30 in {0,...,29}. These starts have distinct t_o, hence their circular order is independent of p. The lane length is w_o n+O(1), with w_o=4/3 for the twelve extended lanes and 1 for the seven others.

Covering the ring is equivalent to checking the integer immediately before *every* start s_v: between two starts an interval cannot begin to fill a hole. Define D(o,v) as the positive cyclic difference from s_o to s_v, taking p (not 0) when o=v. That predecessor is covered iff L_o≥D(o,v) for some o. In particular a short lane may be passed completely by a longer one. The exact threshold to main order is therefore

    n/p >= x_a + O(1/p),
    x_a = max over v in O [min over o in O of d(t_o,t_v)/(30 w_o)],

where d is the positive difference modulo 30, taking 30 on equality. The notation means all primes below n/x_a−C are forced and no primes above n/x_a+C are forced, for an absolute C; the finitely many primes at or below 30 may simply be checked separately. This follows by applying the uniform O(1) errors in the predecessor inequalities.

The eight cutoffs p/n in residue order 1,7,11,13,17,19,23,29 are 40/3,10,15,10,10,15,10,40/3. Exact small replay (scaled by 120 to avoid fractions):

    const O=[0,1,3,5,6,7,8,10,11,12,13,15,16,18,20,21,23,25,28];
    const D=[1,7,11,13,17,19,23,29];
    const B=[0,3,5,8];
    const long=new Set([0,1,2].flatMap(r=>B.map(b=>b+10*r)));
    const mod=x=>(x%30+30)%30;
    for(const a of D){
      const inv=D.find(v=>mod(v*a)===1), T=O.map(o=>mod(-o*inv));
      const H=Math.max(...T.map(v=>Math.min(...T.map((t,i)=>
        (mod(v-t)||30)*(long.has(O[i])?3:4)))));
      console.log(a,120/H);
    }

Direct residue replay checks the disjoint lanes and the largest forced primes through n=512 (804 required, largest 7669, log W_n/n≈11.91958). The modulus-30 prime number theorem gives the logarithmic product in each class as the size cutoff divided by 8, up to o(n); the bounded-band exceptions cost O(log n). Their mean is (2·40/3+4·10+2·15)/8=145/12. See the [fixed-modulus prime number theorem, theta form](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2).

The result is unconditional as a modular obstruction. It does not show the prescribed offsets are prime, does not retain the original width-two height display after scaling, and does not prove a leading-one result. It quantifies why even matching the shared wheel phase is not a cheap reduction from the synthetic family to actual consecutive primes.
