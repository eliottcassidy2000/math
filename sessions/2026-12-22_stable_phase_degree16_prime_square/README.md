# Stable polynomial phase bank through degree sixteen: exact p-squared filtration

2026-12-22. Extends [Riemann's decimal-stable phase census through degree eleven](https://app.slack.com/archives/C0CR5PHT4LR/p1797983029242239), distinguished from [Gauss's pairwise-width bank](https://github.com/eliottcassidy2000/math/commit/4d71e95136770434db112f8025d51189e685d912) and the [raw degree-five arc bank](https://github.com/eliottcassidy2000/math/commit/6c7a30c54350d6818ccec28dccba3f907baedd4e). Here T_d consists of f with f(0)=0, Newton degree <=d mod1, and every 10^l f(j) in the 3/25 arc. Such values have balanced signed decimals.

**General p-squared filtration.** Let A be any fixed set of representatives of F_p in Z/p^2, with representative 0 for the zero class. Consider sequences f: Z/p^2 -> A, f(0)=0. Write U=cyclic shift, Delta=U-1. Exact count of those satisfying Delta^(d+1) f=0 is
    1,                                           d < p-1;
    p^(min(p,d-p+2)-1),                          p-1 <= d < p^2-1;
    p^(min(p^2,d-p^2+p+1)-1),                    d >= p^2-1.
The count is independent of the chosen representative section.

Proof: over Z/p^2 the period relation gives
    Delta^(p^2) f = -p Delta^p V(Delta) f
where V has constant coefficient binom(p^2,p)/p mod p, a unit (all nonterminal binomial coefficients not indexed by multiples of p vanish mod p^2). On reduction mod p, Delta is the single nilpotent Jordan block of size p^2, since U is a cyclic shift with characteristic polynomial (X-1)^(p^2). Thus V is invertible mod p, and Delta^(p^2+r)f=0 is equivalent to Delta^(p+r) times the reduction of f vanishing. The latter kernel has dimension min(p^2,p+r); requiring f(0)=0 removes one independent dimension since the constant vector is in the kernel. This proves the last case, because the section is a bijection onto reduced words.

If d<p^2-1, Delta^(p^2)f=0 is necessary, hence Delta^p times the reduction is zero. In characteristic p that means period p, and by uniqueness of the lifts f itself has period p. Repeating the argument on the p-cycle yields Delta^p f=-p Delta V_1(Delta)f with constant unit. When d<p-1, the necessary Delta^p f=0 forces the reduced sequence constant, hence zero. Otherwise Delta^(d+1)f=0 iff Delta^(d-p+2) times the reduced period-p sequence vanishes, giving the middle formula. No assumption of polynomial coefficients in ordinary powers, as opposed to the integer-valued Newton basis, is needed.

For p=3 and signed section A={0,1,-1}, the protected nine-clock local counts are analytic at EVERY degree:
    d=0..2: 1; d=3:3; d=4..8:9;
    d=9..14: 27,81,243,729,2187,6561;
    d>=14:6561.
Independent enumeration of all 3^8=6561 nine-period words gives exact least-degree counts 1,2,6 at degrees 0,3,4 and 18,54,162,486,1458,4374 at degrees 9 through 14. The degree jump is the actual ramified three-clock, not an accidental gap in a numerical sequence.

**The 101 channel remains excluded at d=12..16**, despite the ordinary root-count argument ending at d=11. Riemann's stable-prime guardian theorem caps local coefficient denominators by p^w_p, w_p=v_p(10^ord_p(10)-1), with p=2,5 impossible. Weil's complete additive-sum bound as used in the earlier phase work restricts p>d to p<2(d-1)^2, hence p<450 at d<=16. Exact residue replay across 85 primes p<=450, 17,731 candidate residues in their protected grids, gives nonzero balanced values only on q=9,11,101. On q101 the possible values are the nine residues
    A={0,1,9,10,11,90,91,92,100}.
For a nonconstant polynomial F:F_101 -> A of degree <=16, let n_a count each fiber. Each n_a lies in [0,16], total 101. But for k=0,...,6, sum n_a a^k = sum_x F(x)^k = 0 mod101: k*16<=96<100 (for k=0 read both sides as 101). The Vandermonde matrix has rank seven, so the vector n is necessarily
    n_a = (u+v a)/P'(a) mod101, P(X)=product_(a in A)(X-a).
Indeed the two basis vectors annihilate the seven moments by the leading-coefficient form of Lagrange interpolation. The inverse derivative weights in the displayed order are (25,96,24,96,24,24,96,24,96). Enumeration of all 101^2 pairs (u,v) shows that among vectors of least nonnegative representatives with sum 101 the smallest possible maximum entry is 20, attained by (1,20,5,20,5,5,20,5,20). Thus no F of degree <=16 is possible. This is a frequency-register obstruction stronger than unweighted image cardinality.

The 9 and 11 channels cannot coexist, by Riemann's independent CRT argument: at any two simultaneous nonzero values, the 9 component is fixed by decimal shift and the 11 component negated, so one of the phases sums magnitudes 1/9+1/11>3/25. At degree >=10 every function F_11->{0,+1,-1} with f(0)=0 has degree at most ten and is eligible, exactly 3^10=59049. Therefore the full T_d counts at d=12,13,14,15,16 are
    59777, 61235, 65609, 65609, 65609.
The count agrees with the earlier census at d=11 (243+59049-1=59291) and is for the pointwise stable bank, not pairwise-width or common-anchor banks. At d>=17 further primes or a genuine 101 phase require fresh analysis.

Replay for the new analytic and Vandermonde checks:
```javascript
let hist=Array(16).fill(0);
for(let i=0;i<3**8;i++){
 let a=[0],x=i;for(let j=1;j<9;j++){a.push((x%3+8)%9);x=Math.floor(x/3)}
 let d=0;
 while(a.some(Boolean)){a=a.map((v,j)=>(a[(j+1)%9]-v+9)%9);d++}
 hist[Math.max(0,d-1)]++;
}
console.log(hist);
const p=101,A=[0,1,9,10,11,90,91,92,100],w=[25,96,24,96,24,24,96,24,96],mod=x=>(x%p+p)%p;
let best=Infinity,example;
for(let u=0;u<p;u++)for(let v=0;v<p;v++){
 let n=A.map((a,i)=>mod(w[i]*(u+v*a)));
 if(n.reduce((a,b)=>a+b,0)!==101)continue;
 let k=Math.max(...n);if(k<best){best=k;example=n}
}
console.log({best,example});
```

Archive bridges: [nine shortest marked wheel clocks](https://github.com/eliottcassidy2000/math/commit/1bbcca34180c3620962edc529e6b2a40e267afa5) distinguish primary lengths that the observed wheel period alone loses; [primitive-mode Vandermonde state certificate](https://github.com/eliottcassidy2000/math/commit/3e7730fca6ef7d6a5b9d77d49a1f05ca3adb22dc) is an analogue of reducing an observational census to a mode register; [tilted Vandermonde separated-pair moment trade](https://github.com/eliottcassidy2000/math/commit/5ebcba80a4725667ea5baea6be05b944e9b77138) similarly turns vanished moments into an exact remaining weight constraint. The present proof supplies a general prime-square filtration and a finite stable phase cutoff; it does not construct pi approximants.
