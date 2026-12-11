# Biased carry clocks retain the Gaussian mixing window

Fix coprime A>B>=1 with A>=10 and B/A<=1/10, and a fixed probability p in [1/4,3/4]. On Q_n=A^n-B^n, run complete tours of the cyclic multipliers u=A/B, taking every long choice independently with probability p. This is the carry-clock endpoint walk at the all-short-relative origin; on the literal fork all words are legal, and fully reachable charts occur for all sufficiently large prime n. Define
~~~
 r=B/A, eta=p(1-p),
 phi(x)=-(1/2)log(1-4eta sin^2(pi x)),
 I_p=sum_{j>=0} phi(r^j/A).
~~~
If integer tours m_n satisfy m_n-log(n)/(2I_p) -> s, the total variation from uniform tends to
~~~
 2 Phi(exp(-I_p s)/sqrt(2))-1.
~~~
The normalized real sum of the n single-carry characters, with their mean phases removed, attains this distance. The independence argument below is an alternative to [Euclid's Wick proof for the fair case](https://app.slack.com/archives/C0CR5PHT4LR/p1796958291484329). The location and one-pulse lower-bound mechanism follow [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796958253255789).

## Energy comparison covering this bias interval

For centered phases |x|<=1/2, phi(x)>=2eta(6.5)x^2. Indeed divide by 2eta and factor out sin^2(pi x), leaving -log(1-y)/y for y=4eta sin^2(pi x). On [0,1/4] the squared sinc ratio sin^2(pi x)/x^2 is at least 8. On [1/4,2/5] it is greater than 0.9/(2/5)^2 and the log ratio is at least 1+3/16. On [2/5,1/2] the squared sinc ratio is at least 4, and y>=0.675 gives log ratio greater than 13/8, already from its first six Taylor terms. The endpoint with a zero Fourier factor is interpreted with infinite energy.

Conversely y<=pi^2/100 on the isolated unit pulse, and -log(1-y)/y <= 1+y/[2(1-y)]. Summing sin^2(pi r^j/A)<=pi^2 r^(2j)/A^2 gives I_p<2eta(10.6)/A^2. In particular J:=2eta(6.5)/(A+B)^2 satisfies 2J>I_p.

## The exact window's Fourier square sum

A frequency has centered phases theta and integer carries k=(AI-BP)theta, where P is the cyclic shift. Conversely theta is determined by k, by the geometric inverse A^(-1)sum_{j>=0}r^j P^j. The carry coordinates are bounded absolutely by (A+B)/2. The complete-tour Fourier coefficient has magnitude exp(-sum phi(theta_i)). A single unit carry has geometric phases r^d/[A(1-r^n)], and one-tour magnitude rho_n=exp(-I_p+O(r^n)); its rotations have identical complex phase.

Choose D=C log n with C large; group carries into cyclic clusters joined by gaps at most 2D. A multi-site cluster of size b costs at least Jb by applying the energy comparison on the union of its carry sites and their successors. A singleton of magnitude >=2 costs at least 4J there. A unit singleton costs at least I_p-O(n^-10) on the length-D one-sided interval carrying its geometric pulse: the remaining clusters contribute a geometric tail bounded uniformly by O(r^D), and phi is Lipschitz near that pulse. All regions used in these charges are disjoint. If there is no separating gap, there are at least n/(2D) sites, and the global bound Js treats the sum by binom(n,s)(A+B+1)^s, negligible at the window.

At m=m_n, all multi-site clusters together contribute o(1) to the Fourier square sum: an individual size b cluster has at most n(2D)^(b-1)(A+B+1)^b descriptions and weight O(1)^b n^(-Jb/I_p), and 2J>I_p. The large singleton contributions vanish by the same bound with exponent 4J/I_p. Summing over collections is dominated by the exponential of these activities, with a factor 1/j! for j distinguishable-position clusters. The unit singleton activity is bounded, and fixed j separated unit carries have (2n)^j/j! (1+o(1)) choices and energy j I_p+o(1/log n). Each is a valid centered phase vector by the geometric inverse, with distinct residues because k is recovered from centered phases. Summing these fixed-j contributions and bounding their tails by the exponential series gives
~~~
 E_uniform L_n^2 -> exp(2 exp(-2I_p s)).
~~~

## One scalar achieves the full profile

Let chi_j denote the n unit pulse characters, and let w_n be the phase of their common Fourier mean after m tours. Set X_n=sqrt(2/n) sum_j Re(conj(w_n) chi_j). Its mean under the walk tends to mu=sqrt(2)exp(-I_p s).

Represent a sample under the walk by independent Bin(m,p) digits D_i, through the endpoint address sum. For the uniform comparison, use independent uniform digits in [0,A-1]; their pushforward differs from uniform endpoints by O((B/A)^n), by the carry collision count (each doubled class lies in the all-low box). Each unit-pulse character is an exponential of a geometric weighted sum of these independent digits. Truncating the pulse after D terms changes the whole normalized sum uniformly by O(sqrt(n)(m+A)r^D)=o(n^-2), so the truncated summands are D-dependent on the circle.

Under uniform endpoints the distinct pulse characters are orthogonal, including their conjugates, by uniqueness of centered carries. Thus the normalized variance is 1. Under the walk, each unscaled real-part variance tends to 1/2, since two times the unit carry has energy at least 4J. For distinct sites within distance 2D, each sum or difference frequency has two unit carries (the geometric phases remain strictly inside the centered interval), and energy at least 2J, hence covariance O(n^(-J/I_p))+O(n^-1). The truncated representation makes distant covariances exactly zero, up to the negligible truncation error for the original. Thus the variance also tends to 1 under the walk.

In either experiment cut the circle into independent blocks of length floor(n^(1/4)) separated by discarded gaps of length 2D. There are O(n^(3/4)D) discarded sites, and since the centered truncated summands are bounded and D-dependent their discarded variance after normalization is O(n^(-1/4)D^2)=o(1). Each normalized retained block is bounded by O(n^(-1/4)), so the elementary independent-array CLT applies. Hence X_n tends to N(0,1) under uniform and N(mu,1) under the walk.

Finally the exact limiting likelihood second moment is exp(mu^2). Approximating the Gaussian likelihood exp(mu X-mu^2/2) by bounded continuous functions and expanding squared error as in [the tournament cutoff argument](https://github.com/eliottcassidy2000/math/commit/c79c8fabfda57756d7f02f5af796cd9b86e210c9) proves the total variation profile and sufficiency of the single scalar. This is a finite clock mixing theorem, not a height estimate for one integer orbit.
