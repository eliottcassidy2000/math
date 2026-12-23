# Dimers restore most of the singleton-collision charge

This extends the [local primary obstruction](https://github.com/eliottcassidy2000/math/commit/49716a4701ad42b437605272c8a828b6a77ee778) for the decimal m=19 anti-return at first excess. Status: full finite classification through 9,405,998,364 lanes; not an all-lane theorem or a statement about pi.

Put C=92378, M=C+1, D=16778. Keep the noncentral upper bound U=1-(D/M)(1-2/M)^2 from the named two-position obstruction. On the central side, augment the polymer bank from only singletons to singletons and length-two intervals. Work at r>=5; the earlier theorem covers smaller r. In the exact interval model every length-two weight is at least v=9/(11 C^2): its stay factor is at least 1, its closing factor at least 9/11. Thus one may replace every dimer weight by v for a monotone lower bound. Singletons all have weight 1/C except for at most one defect, of relative weight 9/11.

Use independent occupation with p=1/M for the r singletons and q=v/(1+v) for the r dimers. Their unrestricted mass, including the base C^r, is M^r (1+v)^r. A legal set forbids simultaneous occupancy of incompatible polymers. Count the pairs: r singleton-singleton adjacencies, 4r mixed adjacencies (each dimer overlaps or abuts four singleton positions), and at most 2r dimer-dimer adjacencies (start positions within two steps in either direction). The named even-parity defect discounts by the nonnegative decreasing factor 1-(2/11)X_d; for odd r omit it. All forbidden-pair complements are decreasing, so Harris's inequality gives the central lower bound

    F_central/M^r >= a B^r,
    a = 1-2/(11 M),
    B = (1+v)(1-p^2)(1-pq)^4(1-q^2)^2.

This pays the actual incompatibility between occupied intervals. The dimer activity restores 9/11 of the leading singleton collision charge; the new mixed conflicts cost order C^-3 and dimer-dimer conflicts cost order C^-4. In particular the comparison scale improves by roughly 11/2. No assumption is made that typical central packets consist only of singletons and dimers; this is a subpartition.

## Exact cutoff

The sufficient comparison a B^r > U succeeds at r=9405998364, but not at the next lane. Bounds on logs use the positive atanh series and a geometric remainder; arithmetic below is integer exact.

```js
const M=92379n,C=M-1n,D=16778n,Q=10n**50n,T=11n*C*C,V=T+9n;
const an=11n*M-2n,ad=11n*M;
const bn=V*(M*M-1n)*(M*V-9n)**4n*(V*V-81n)**2n;
const bd=T*M*M*(M*V)**4n*(V*V)**2n;
const un=M**3n-D*(M-2n)**2n,ud=M**3n;
function logBounds(a,b){
 if(a<b){const [l,h]=logBounds(b,a);return[-h,-l]}
 const p=a-b,q=a+b;let l=0n;
 for(let i=1n;i<61n;i+=2n)l+=2n*Q*p**i/(i*q**i);
 const x=61n*q**61n*(q*q-p*p);
 const t=(2n*Q*p**61n*q*q+x-1n)/x;
 return[l,l+30n+t];
}
const L=logBounds(an*ud,ad*un),S=logBounds(bd,bn);
const R=9405998364n; if(!(L[0]>R*S[1] && L[1]<(R+1n)*S[0]))throw Error('cutoff');
```

Archive splices:
- [Golay excursion vs carry depth](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md): an occupied neighboring pair can be repaired by a single longer excursion.
- [Odd clock conditioned defect law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): the correct penalty is on named incompatibilities, not an entire tape.
- [Conditional insertion quantiles](https://github.com/eliottcassidy2000/math/blob/main/research/poset-conditional-insertion-exact-comparison-quantiles.md) explain why the marked noncentral witness can stay unchanged as we replace the lower bank.

The principal remaining problem is comparing a local noncentral repair against the same exterior transfer without any extensive loss. Failure of the sufficient comparison at its next lane is not a rival word.
