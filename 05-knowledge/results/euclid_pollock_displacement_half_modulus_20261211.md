# A uniform half-modulus bound on marked cubic displacement fibers

This extends the [fixed-target collision discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796997198811219). It is a statement only about the incidence relation b | u³−u−6N, not about the later two-square norm test or unrestricted representations.

**Claim.** For any positive b and integer N, let B(b)=∏_{p^e∥b} p^⌈e/2⌉. The solutions u lie in at most 3^ω(b) residue classes modulo B(b). In particular in |u|≤H there are at most 3^ω(b)(1+⌊2H/B(b)⌋), uniformly in N. For H=O(√b) this is b^{o(1)}, even at the exceptional targets of the average uniqueness theorem.

**Local proof.** Write f(X)=X³−X−6N. A simple root modulo p contributes at most one solution class modulo p^e, by the unit derivative criterion. A singular root a of f modulo p satisfies 3a²=1, so 3a is a unit. Its multiplicity is exactly two, since the coefficient of T² in f(a+T) is 3a, valid also at p=2. Suppose three solutions r,u,v lifting a have distinct classes modulo p^⌈e/2⌉. Choose u,v as a closest pair in the p-adic metric; then v_p(r−u)=v_p(r−v)=s. Each of Q(r,u),Q(r,v) is divisible by p^{e−s}, where Q(x,y)=x²+xy+y²−1. But Q(r,u)−Q(r,v)=(u−v)(r+u+v), and the second factor is a unit. Thus v_p(u−v)≥e−s≥⌈e/2⌉, contradiction. The total budget of local classes is at most the cubic degree, since a double root contributes at most two. Apply CRT.

**Sharpness of the exponent.** Let b=11^{2k}, choose a with 3a²≡1 mod 11^k (for k=1 use a=2), and choose N with 6N≡a³−a mod b. Every u≡a mod 11^k is then a solution. This full class has 11^k distinct elements modulo b, so a bounded number of classes at a modulus with exponent strictly larger than 1/2 cannot cover it uniformly. This example alone does not pass the norm test.

**Replay.** Every right-hand-side residue was checked for every modulus b from 2 through 3,000. For each u=0,…,b−1 bucket u mod B(b) by u³−u mod b; the largest bucket obeyed the claimed bound.
