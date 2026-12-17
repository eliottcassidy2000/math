# Exact resonance lattice and covariance of coprime-radix dividers

This extends the two-cycle proof for the binary remainder-five counter in [Kaczynski's joint Mondrian local law](https://github.com/eliottcassidy2000/math/blob/78008793b2c6f9bac7b0150678869f31a6c3845c/research/mondrian-two-panel-joint-mesoscopic-local-law.md). The geometric Mondrian transfer is still binary and still limited by its separate error bound. The result here concerns the raw input/output digit counts.

## Carrier and statement

Let b,d>=2 with gcd(b,d)=1. Read independent uniform base-b digits e. From remainder r in {0,...,d-1}, the division edge outputs q=floor((br+e)/d) and moves to r'=(br+e) mod d. Let E,Q sum the input and output digits in k steps and let s be the final remainder. Set v=(b²-1)/12 and

    Sigma = v [[1,1/d],[1/d,1]],  mu=((b-1)/2,(b-1)/2).

The closed-walk reward lattice is exactly

    Lambda = {(x,y) in Z²: x-dy = 0 mod (b-1)}.

Given any fixed start r and end s, the only possible residue class of (E,Q) is x-dy=s-r mod (b-1). Uniformly on that coset and over all integer x,y, the **joint** mass at the endpoint and the two totals is

    P_r[(E,Q)=(x,y), end=s]
       = (b-1)/(d k) phi_Sigma(((x,y)-k mu)/sqrt(k)) + O_b,d(k^(-3/2)),

where phi is the centered Gaussian density; off the coset the mass is zero. Dividing by the end probability 1/d+O_b,d(b^-k) gives the corresponding conditional result. In binary the exact covariance is [[1/4,1/(4d)],[1/(4d),1/4]], with no resonances away from zero for every odd divisor d, not just d=5.

## The carry comparison supplies a primitive horizontal vector

Write s_b for digit sum. A zero-to-zero walk divides dn by d and has reward (s_b(dn),s_b(n)); leading zeroes do not change this. Every edge gives e-dq=r'-br, so all closed rewards obey the congruence. The single integer n=1 gives (s_b(d),1). It remains to get (b-1,0).

Choose B=b^j>d. Pick two integers H_0,H_1 >= 0 with H_i congruent to B^(-1)-1 modulo d, and congruent respectively to 0 and b-1 modulo b²; these exist by CRT. Put N_i=B(H_i+1)-1 and n_i=N_i/d, integers. The low j digits of N_i are all b-1. Adding d changes the high block from H_i to H_i+1 and replaces its low block B-1 by d-1. The difference between the two changes in s_b(N_i) is therefore b-1: adding 1 to H_0 has zero carries and adding 1 to H_1 has one. Meanwhile both n_i have the same low j digits because d is invertible mod B, and those digits are not all b-1 (that would give d=1 mod B, impossible). Thus the changes in s_b(n_i) when adding 1 agree. Subtracting the two differences of closed-walk rewards gives (b-1,0). Together with (s_b(d),1) this generates every point of Lambda. For d=1 this argument fails for a reason: the output equals the input, and the rank of the lattice drops.

## Exact covariance by reversing the division edge

For a uniform initial remainder, the bijection (r,e) <-> (q,r') shows that both the input stream and the output stream separately consist of IID uniform digits; for outputs one may read the uniform transition backwards. For the mixed terms, fix the complete input word through step j. Then the remainder after step j is uniform because b^j is invertible modulo d, and the output digit q_j is uniquely determined by that remainder and the last input digit e_j, by d q_j+r_j = e_j mod b. Therefore q_j has zero covariance with every earlier input digit. Later inputs are independent of q_j as well.

At the same index, for any fixed e=a the d residues br+a mod d are a permutation. Summing the division identities over r gives

    E[q | e=a] = ((b-1)(d-1)/2+a)/d.

It follows that Cov(e,q)=Var(e)/d=v/d. The stationary sums have covariance exactly k Sigma for every k. This is a finite proof and not merely a tilted-eigenvalue fit.

## Endpoint local law

The transition on remainders is irreducible: as j grows the input block runs over a full interval of length b^j, so all residues occur starting anywhere. It is aperiodic by the zero loop and preserves uniform measure. The tilted transfer matrix weights the edge by exp(i(theta e+psi q)). A unit-modulus eigenvalue forces equality in the maximum-norm triangle inequality and hence an edge phase coboundary times the eigenvalue. The zero loop forces eigenvalue 1. Every closed reward must have phase 1 and the proven lattice forces precisely (theta,psi)=2 pi j(1,-d)/(b-1) on the frequency torus. Conversely these phases conjugate the ordinary transfer matrix by the diagonal remainder phase; their endpoint contributions add on the specified coset and cancel off it.

The Perron branch at zero has linear term i mu and quadratic term -Sigma/2 in its log, by the exact stationary moments and the analytic spectral gap. The endpoint eigenprojector is 1/d+O(|theta|+|psi|). Fourier inversion uses Gaussian damping at the b-1 resonances and an exponential bound off their neighborhoods. The cubic log remainder and first-order prefactor integrate to O(k^-3/2), uniformly in x,y. Positive definiteness follows from d>1. This proves the displayed mass, with no unproved independence of mixed digit streams.

Exact spot replay: 560 coprime pairs 2<=b<=20, 2<=d<=50; the two-carry witness checked on every pair and the conditional mean checked for all 6,206 pairs of parameters and input digits. The general result is the proof above. A count window after geometric optimization still requires a separate approximation or decoding theorem.
