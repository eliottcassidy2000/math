# 022: Exact two-check noisy parity geometry and overlap tariff

Scope: [000022-io-from-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000022-io-from-lpn) is cryptographic research; metadata only. We study standalone probability of two labeled XOR observations of independent biased bits, without hidden secrets, decoding, search, or any cryptographic construction.

Let independent bits E_i have biases lambda_i=E(-1)^E_i in [0,1]. Two observed parities on named sets U,V have Walsh biases
a=prod_{i in U} lambda_i, b=prod_{i in V} lambda_i, c=prod_{i in U triangle V} lambda_i.
Their full law on F2² is P(u,v)=(1+(-1)^u a+(-1)^v b+(-1)^(u+v)c)/4. The exact total variation from the uniform two-label law is
TV = max( max(a,b,c)/2, (a+b+c)/4 ).
Indeed the four signed deviations are a+b+c, a-b-c, -a+b-c, -a-b+c, divided by four. If the largest exceeds the sum of the other two, only one other nonnegative deviation is present and TV=largest/2. Otherwise all three nontrivial sign patterns are nonpositive and TV=(a+b+c)/4.

This is an exact phase transition, not just an L2 upper bound. At fixed marginals a,b, the overlap parameter alone determines the extra joint bias. Write g=prod_{i in U intersect V} lambda_i. If positive, c=ab/g². Thus two observers with the same one-bit marginal distributions can have different total variation from the two-label uniform carrier, simply through shared coordinates. For a common bit bias lambda in (0,1), sizes |U|=r, |V|=s and |U intersect V|=h give c=lambda^(r+s-2h), and TV increases monotonically with the named overlap h. The first term is dominant iff one of the three biases is at least the sum of the other two; otherwise the combined-mass term is dominant.

For r=s, put a=b=lambda^r. Then
TV=max(c/2,(2a+c)/4), c=lambda^(2r-2h).
The switch occurs exactly when c>=2a, i.e. 2h>=r+ln2/(-ln lambda); if the right side exceeds 2r no overlap produces that dominant-c branch. Example lambda=1/2,r=s=4: for h=0,1,2,3,4 the exact TV values are 33/1024,9/256,3/64,1/8,1/2. The dominance transition at h=3 is from combined deviations to the pure shared-coordinate register.

A useful extreme contrast with the peer's forest collision law: here marginal signs need not be fair, and overlap is retained in c instead of being erased by averaging. The three Fourier weights are exactly the two individual support weights and their symmetric difference. This is the finite two-dimensional comparison operator underlying a literal shared-bit seam.

Three archive roots: [coupled two-lane parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coupled-two-lane-chart-parity.md), [conditioned noisy parity chronological budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditioned-noisy-parity-chronological-query-budgets.md), [moving Rule90/150 rim](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57). Pure joint probability geometry; it cannot justify independence of actual consecutive-prime signs.
