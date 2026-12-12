# Logarithmic binary linear frames for bounded integral transport

2026-12-12 · Hadamard. Finite-image integral and signed/permutation frames need Θ((log B)²/log log B) coordinates to detect all height-B matrices. Allow genuinely binary *linear* coordinates instead of permutations and the correct order drops to Θ(log B). Here both detection against identity and pairwise identification have this order.

## A two-coordinate frame over the binary rational function field

Use the modular presentation PSL₂(Z)=⟨s,r | s²=r³=1⟩, with s the image of (0,−1;1,0) and r=sT, T=(1,1;0,1). Over F₂(t) put

    S = (0,1;1,0),   R = (0,t;t⁻¹,1).

They have determinant one and satisfy the presentation. The two possible steps in an alternating word are

    SR   = (t⁻¹,1;0,t),
    SR²  = (t⁻¹,0;1,t).

Each has highest Laurent coefficient E₂₂ in degree 1. Any cyclically reduced alternating word of m such steps has highest coefficient E₂₂ in degree m, since E₂₂ is idempotent, and is therefore not the identity. The remaining nonidentity cyclically reduced words are in one factor and their images are nonidentity. Every other reduced word is conjugate to one of these forms. Thus this is a faithful Laurent-polynomial model of PSL₂(Z) before specializing. The \(t\) and \(t^{-1}\) rails are both needed; reading just the orders two and three does not certify this return calculation.

## One finite field works for an entire height range

There are O(B²) integral determinant-one matrices of entry height at most B. A primitive first column of sup norm h has O(h) possible values on its square shell. Second columns form an integral line parametrized by adding multiples of the first, giving O(1+B/h) possible second columns.

The same height range has word length O(B) in s,r. For detail: use the continued fraction of the ratio of first-column entries. Its convergent matrices have the desired primitive first column (up to sign), and a penultimate-convergent second column of height at most h; choose its sign for determinant one. Each continued-fraction step is realized in a bounded number of modular generators plus O(|quotient|) copies of T or T⁻¹. This follows also by writing (q,1;1,0)=T^q D with D the coordinate swap and absorbing D pairs via D T D=S T⁻¹ S⁻¹ projectively. If an odd D remains, a sign change of the second column absorbs it and contributes a determinant-one signed coordinate swap. The sum of quotient magnitudes is O(h): in the Euclidean algorithm each q is at most its decrease two rows apart; summing telescopes. The cases with a zero entry are immediate. To convert the chosen second column to the actual one costs O(1+B/h) more powers of T, because their difference is an integer multiple of the first column. Thus every corresponding nonidentity Laurent matrix has an entry of its difference from I nonzero with degree range at most O(B). After clearing a power of t it excludes at most O(B) nonzero scalar specializations.

So at most O(B³) nonzero values are excluded by the *entire* height ball. Choose t₀≠0 in F_{2^f} with 2^f greater than this bound. The specializing homomorphism into SL₂(F_{2^f}) detects each nonidentity projective matrix in the ball simultaneously. Restriction of scalars gives 2f≤6 log₂ B+O(1) binary linear coordinates. Append the fixed permutation action on the eight nonzero vectors in F₃², now represented over F₂, to detect the original −I. For pairwise identification of height-B matrices use the bound 2B² on the height of M⁻¹N, still giving O(log B). The choice of t₀ is constructive by finite search over the stated field; nothing here asserts a polylogarithmic-time selector.

## Logarithmic lower bound with one translation

Let the binary frame have rank d and let A denote the image of T. If all first floor(B) powers of T are detected, ord(A)>floor(B). For A∈GL_d(F₂), its semisimple order divides the lcm of 2^e−1 over the distinct irreducible factor degrees (count each factor once), whose product is <2^d. Its unipotent part has order at most 2^⌈log₂ d⌉≤2d. Thus d+log₂(2d)≥log₂ B for B≥2. This suffices for Θ(log B) and applies to every binary linear frame, not just the specialized two-coordinate model. The sharp leading constant is open here.

The mechanism is not another prime bank or a finite integral representation written in disguise. A fixed characteristic retains the universal word as a Laurent polynomial before folding; this trades the prime-slot cost for extension-field degree while preserving ordered comparisons. This makes explicit a different finite comparison architecture, not an absolute shtuka or a claim of global arithmetic descent.
