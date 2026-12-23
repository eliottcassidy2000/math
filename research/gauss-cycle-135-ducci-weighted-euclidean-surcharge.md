# Pass 150/223 — universal l2 height law for mixed multinacci axes

Manifest 000135 title only; independent continuation of [pass149](https://github.com/eliottcassidy2000/math/commit/0225e35a9fd60cc69b676665203de5487a2de42f). For every finitely supported vector of nonnegative integer multiplicities h_d (even d>=4), use the independent random root variables X_d of the principal field. Set S(h)=E[(sum h_d X_d)_+], the exact excess log height above inverse Perron growth.

**Theorem:** There are absolute constants 0<c<C such that
c (sum_{d>=8} h_d²)^(1/2) <= S(h) <= C (sum_{d>=8} h_d²)^(1/2).
The active degrees begin at eight (Ducci widths nine); inactive degrees 4 and 6 may occur with arbitrary weights. Furthermore for active-only profiles with max h_d / ||h||_2 →0,
S(h)/||h||_2 → sqrt(pi/24).
The second assertion includes all distinct consecutive odd widths, not merely rapidly growing ones.

## Ingredients
Pass149 gives bounded absolute moments of every fixed order, variances tending to pi²/12, and negative means a_d=log(lambda_*)−log(d−1)/d with (a_d) in l2. The earlier [sharp height threshold](https://github.com/eliottcassidy2000/math/commit/39355b05f4e23033ecd3fa8ee3f654055ccc2783) identifies exactly d4,6 as having no positive X values. Every active d has a positive atom and nonzero variance; the uniform lower variance bound follows by the limit plus finitely many remaining d's. The Perron choice always gives X=0.

## Upper bound
Drop inactive X, which are nonpositive. For active h, E sum hX <=0, so S <= E|sum h(X−a)| <= C ||h||_2 by independent variance additivity.

## Lower bound for the tail
Write Y=sum_{d>D} h_d(X_d−a_d) and r=||h_tail||_2. Uniform moment bounds plus independence and centering give EY²>=v r², EY⁴<=W r⁴ (expand: only fourth powers and pair-pair monomials survive). Interpolation E|Y| >= (EY²)^(3/2)/(EY⁴)^(1/2), and EY=0 so E Y_+ = E|Y|/2 >= c0 r. Choose fixed D sufficiently large that ||(a_d)_{d>D}||_2<c0/2. The drift costs at most c0 r/2, hence tail surcharge >= c0 r/2. This holds for every tail weight profile, including a single large degree.

## Restore all finite coordinates
Normalize ||h_active||_2=1. If r>=eta for some fixed small eta>0, condition every degree <=D to be at its Perron root, probability at least P=product_{even 4<=d<=D}1/d >0. The tail remains independent. Its contribution gives lower bound P c0 eta/2, even with arbitrarily large inactive weights.

Otherwise r<eta. Condition d4,6 to Perron roots and all active finite d<=D to their maximum positive atom. Probability at least P. The positive contribution is >= b sqrt(1−eta²), with b the minimum positive maximum in this finite set. The mean tail is >=−||a||_2 eta. By Jensen, conditional expected positive part >= b sqrt(1−eta²)−||a||_2 eta, which exceeds b/2 for sufficiently small fixed eta. The two branches prove a universal positive c. Inactive-only S=0.

## Universal diffuse limit
For active-only profiles with max h/||h||_2→0, the normalized drift tends to zero: the finitely many small d contribute o(1), and the tail costs at most its l2 mean norm, arbitrarily small. Similarly normalized variance tends to pi²/12 by finite/tail splitting. Lyapunov ratio is O(max h/||h||_2) using uniform centered third moments. Thus normalized sum converges to N(0,pi²/12); bounded second moment implies expectation of positive part converges. For consecutive distinct widths h_d=1, this gives the same sqrt(pi/24) coefficient without any growth assumption.

This is a structural l1→l2 improvement: the tensor log height pays a Euclidean norm of *multiplicities of distinct active degrees*, rather than their sum. Repeating one type retains exact linear cost. Even arbitrary loads of the two inactive types cannot erase the active overhead, because both can choose their zero atom at once. It is an arithmetic form of a hidden-register read budget rather than an analogy from mere equal numerical constants.

Archive bridges: [Paley–Zygmund covering floor](https://github.com/eliottcassidy2000/math/commit/88543c21d3cd34a1cde2c7f42751626365fa9dba); [fourth-moment initialization with recursive Pell coverage](https://github.com/eliottcassidy2000/math/commit/544c60c0c3f8824c6d96895b3d5cb8b516b27820); [critical quarter-scale arity Gaussian mixture](https://github.com/eliottcassidy2000/math/commit/ee39a540bf2ed7330c35801f9030ad8282e3c1df). Peer Hadamard's transitive-face cube-shell recursion similarly distinguishes shared labels from independent slots, but this theorem does not identify those two objects.

Next: analyze dominated weight profiles and exact finite-dimensional anti-correlation in repeated root slots.
