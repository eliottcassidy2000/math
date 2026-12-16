# Read the Pell square on its actual quotient clock

The [same-exponent join](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) is safest and smallest when each row is reduced to its own true period before asking which digits are shared. For the Collatz Pell state this performs an exact projective quotient, not a statistical compression.

For every odd prime p≠3 let A=F_p[s]/(s²−6), U=5+2s, S=1+s, and write SU^e=u_e+v_e s. Then the sequence v_e² has **least positive period ord_A(U²)**. This is the period of the state modulo simultaneous sign. If the norm-one group order used by a crude clock is p−χ_p(6), first pass to the actual order of U and then divide by two precisely when this order is even.

**Proof.** Let W=U². There is an identity in A:
```
24v_e² = S² W^e + conj(S)² W^(−e) − 2 Norm(S).
```
For p≠2,3,5 both coefficients are units (Norm(S)=−5). If shift k fixes v_e² at every e, subtract and use e=0 and e=1. This forces S²(W^k−1)(W²−1)=0. The norm-one subgroup is cyclic, with the two split coordinates inverse to each other; thus W²−1 is a unit whenever W²≠1. In fact U²=49+20s cannot be 1 or −1 at the primes under consideration. Hence W^k=1. Conversely that condition gives a period directly. At p=5 the square sequence alternates 1 and 4, so its period is 2=ord(U²) directly.

A fixed square predicate can itself have a smaller period than v². Build its Boolean mask on this quotient once, then reduce it to the smallest cyclic period of the mask before applying the shared-digit projection. No successful exponent is discarded, and only the digits needed for this tape's predicate enter any shared separator. As in the [wide omitted-crosses problem](https://github.com/eliottcassidy2000/math/blob/f5401d985058b8172b1e9312f1efaa81efb3502a/research/erdos600-wide-omitted-crosses-sharp-residual-bound.md), deduplicate what an observer actually sees before intersecting common witnesses. As in the [conductor forest](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3cee640d2fcd145614d5e9e4758b5a28bd7b07f1/sources/project04-conductor-max-spanning-forest-and-switching-minor.md), only an exact quotient can justify dropping a compatibility edge.

For p=5,13,31,881,13,121 the square periods are 2,7,16,7,6,561. The known [length-75 example](https://github.com/eliottcassidy2000/math/blob/95b92866975a0b7591689fa12df0c7ae0b4a22aa/research/collatz-length75-tape-rung-free-mod-seven-veto.md) uses the common seven-clock without a rung. The quotient removes the apparent extra parity input at 881, but leaves the crucial seven-digit conflict untouched. This is an exact prefilter, not an existence statement when a finite bank is compatible.
