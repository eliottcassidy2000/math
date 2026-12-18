# Ordered gaps force a positive Collatz cycle outside its first dyadic band

For the accelerated odd map T(x)=(3x+1)/2^a, a=v_2(3x+1), consider a primitive positive cycle with k odd sites and minimum m>1. Let s be the number of odd sites outside [m,2m), and e the number of edges exiting that band. Then

    k-s-1 ≤ (3e+1)(1+log_3(m/2)).

Taking the period restrictions in [Banthia's cycle project](https://github.com/anotb/collatz-density/blob/main/cycles/README.md) on their stated trajectory inputs, and the standard explicit bound for two logarithms, this gives **more than 68,000 odd sites at or above twice the minimum in every possible nontrivial positive cycle**. In particular the single-dyadic-band model is impossible. This does not exclude any length regardless of shape, or prove convergence.

## The rank graph

Along an in-band edge a=1 or 2. In increasing source order, the a=1 branch precedes the a=2 branch: the cut is 3x+1=4m. Within each branch the map increases, but the blocks switch order: a=1 images are at least (3m+1)/2 and a=2 images strictly below it. This is a partial rank rotation.

There are k-s-1 ordinary gaps between consecutive band sites. A gap has a directed successor if both endpoint edges stay in-band on the same branch and their images form another consecutive band gap. At most 2e gaps touch an exiting site, and at most one crosses the branch cut after exits are removed. For the remaining gaps, an intervening image rank can come only from a site that entered from outside (an in-band predecessor would have to lie strictly between consecutive sources on the same increasing branch, since image blocks are disjoint). There are e entries by permutation of the cycle. Open image gaps are disjoint by branch monotonicity and the block separation, so each such entry spoils at most one gap. Thus at most 3e+1 gaps have no successor.

The successor map is injective, and on each good step the marked difference multiplies by 3/2^a. No directed gap loop can close, by unique factorization, so the gaps are a union of at most 3e+1 paths. After j good steps the last gap is a nonzero multiple of 2·3^j: all gaps are even and division by two leaves the 3-adic count unchanged. Every length is less than m. Thus each path has at most 1+log_3(m/2) gaps. A band with just one site already satisfies the stated inequality.

## Numerical consequence from the source's period input

Write h for the total halvings. The cycle product gives

    1+Lambda = 2^h / 3^k = product_x(1+1/(3x)),
    log(1+Lambda) ≤ k/(3m),    h≤2k.

The [real Matveev inequality in Bugeaud–Mignotte–Siksek, Theorem 9.4](https://annals.math.princeton.edu/2006/163-3/p05) with rational bases 2 and 3 gives Lambda > exp(-6·10^8(1+log(2k))); its numerical coefficient 1.4·30^5·2^4.5·log(2)·log(3) is <6·10^8. Using log(1+Lambda) ≥ min(1,Lambda)/2 gives m < k exp(6·10^8(1+log(2k))). In particular

    1+log_3(m/2) < L(k)
      := 1+(log(k/2)+6·10^8(1+log(2k)))/log 3.

Banthia's unimodular decomposition k=Qu+qv with u≥1,v≥0 gives k≥4,300,088,629,776,831. Let K0=4.3·10^15. From log(2K0)<37 and log 3>1.09 we get L(K0)<2.1·10^10. Also L(k)/k decreases for k≥K0, as L is affine in log k with the displayed coefficients. Since e≤s, if s≤68,000 the gap inequality yields
   
    1 ≤ (s+1)/k + (3s+1)L(k)/k
      < [68001+(3·68000+1)·2.1·10^10]/K0 < 1.

## Archive transfer

[Two-clock signed returns](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2) remove affine terms by comparing named rails. The [two-sign square-sum matching](https://github.com/eliottcassidy2000/math/commit/93b33c8315e717059cd3909891ca4138b5456ef0) counts paths after separating affine branches. The [Pell phase clock](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983) distinguishes a rank rotation from independent rays. Here the combined object is a deterministic ordered comparison along a Collatz cycle. The structural bound uses only gap cancellation, integer divisibility and genuine entries/exits. The absolute numerical exclusion additionally uses the external period and logarithmic inputs.
