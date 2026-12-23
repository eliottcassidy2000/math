# 222 — Exact common fair-bit tape completion clock for several rational laws

Source [222 model-translation verification](https://github.com/anthropics/crypto-notes/tree/main/notes/000222-security-games-against-vcvio), tree 23224ea311fac8e96daf88920ff3d027a9cac9d9. This folder has Lean game correspondence and soundness documentation, not a TeX paper. We read the README, relevant SOUNDNESS scope and rational dice translation Games/Rational/Dice.lean (named weighted conditional draws, explicit fallback, preservation of query budgets). The source itself states running time is not compared. Peer [exact single-sampler fair-bit tail](https://app.slack.com/archives/C0CR5PHT4LR/p1797994562225169) and [rational expected costs](https://app.slack.com/archives/C0CR5PHT4LR/p1797995891035709) analyze the missing bit resource. We extend to the exact simultaneous COMPLETE-TIME budget for arbitrary many laws on one fair tape, and distinguish it from independent product laws. Pure probability and defensive model verification; no attack recipe or change to any security game, no independent Lean rebuild.

Three archive roots: [dyadic-sign-tape-two-batch-boundary-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-sign-tape-two-batch-boundary-budget.md); [dyadic-phase-histogram-popcount-law.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md); [complementary-checkerboard-shifts-sharp-dyadic-denominator.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-checkerboard-shifts-sharp-dyadic-denominator.md). The sign-tape intervals keep actual prefixes, phase histograms price exact dyadic residues, complementary shifts distinguish separate budgets from shared allocation. Our exact clock retains the physical same-tape constraint, not merely individual average bit costs.

## Simultaneously optimal shared stopping theorem

Let p^(j) be arbitrary finite distributions (real probabilities, including the abort outcome as a marked atom when necessary), j=1..h. We may sample each law using one common infinite fair binary tape, without prescribing output correlations. Each sampler stops at its own prefix stopping time tau_j. For every nonnegative integer k write
 B_j(k)=2^k-sum_i floor(2^k p_i^(j)),
 r_j(k)=2^-k B_j(k).
The exact optimal common-tape completion law is
 inf Pr(max_j tau_j>k) = max_j r_j(k) FOR ALL k simultaneously.
A single family of deterministic-prefix samplers attains it, and all individual stopping times also attain their own optimal tails. Consequently minimum E max_j tau_j = sum_{k>=0} 2^-k max_j B_j(k). The result also decides every prefix deadline or arbitrary nondecreasing completion-time tariff, not just expectation.

Proof lower bound: if outcome i already reported by k bits, its probability is an integer multiple of 2^-k not exceeding target p_i. Summing floors bounds completed mass of each law. Maximum time exceeds k whenever ANY one sampler does, hence at least max of the lower tail bounds. For attainment use the peer single-law digit tree but require a canonical placement of *all* leaves: at depth k allocate floor(2^k p_i)-2 floor(2^(k-1)p_i) newly stopped words for outcome i, take these successively from the lexicographically LEFTMOST unallocated words. (At depth zero use floor(p_i).) All previously allocated words and their descendants are an initial lex segment by induction. Total prefix capacity follows from sum p_i=1, so the unallocated words form precisely the suffix of length B_j(k). Each law's eventual mass is p_i because the floor approximation tends to it. Across laws at every depth the unfinished suffixes are nested on the SAME tape, so their union equals the longest suffix. This attains the bound simultaneously for all k. In fact all stopping times are comonotone: for any separate deadline k_j for each law the joint completion probability is min_j(1-r_j(k_j)), because each completion event is an initial interval of the uniform tape. The construction captures the entire extremal common-clock deadline profile, not only one common deadline. There is no output independence guarantee.

## Rational closed formula

If law j has common denominator D_j=2^s_j d_j with d_j odd and numerators a_i summing to D_j, then B_j(k)=sum_i ((2^k a_i) mod D_j)/D_j is an integer. After s_j, B_j(k) is periodic of period dividing ord_(d_j)(2); set period 1 for d_j=1. For s=max s_j and L=lcm_j ord_(d_j)(2), B(k)=max_j B_j(k) is periodic after s with period dividing L. Exact rational optimal common tape mean:
 sum_{k<s}2^-k B(k) + 2^-s [sum_{j=0}^{L-1}2^-j B(s+j)]/(1-2^-L).
Dyadic phases and odd denominator orders therefore have distinct roles: the former determine preperiod, the latter the complete periodic overlap clock. Uniform D-point law has B(k)=2^k mod D. A law with one uniform dyadic size 2^a and another uniform larger size D>=2^a needs no extra common expected time: for k<a, the larger law is necessarily unfinished, and for k>=a the dyadic sampler has finished.

Important independent-output comparison: if independent outputs are REQUIRED, the product law must be sampled; use the single-law bound on the Cartesian product distribution to get exact optimum, which may be smaller than sequential sampling costs but never the correlated common-clock optimum. For uniform3 and uniform5, sequential fresh cost 94/15, optimal independent joint uniform15 cost64/15, correlated common completion18/5. For uniform3 and uniform7, common completion32/9 exceeds the larger individual mean24/7: neither stopping trace dominates at every depth. For uniform5 and uniform7, exact common 15304/4095. Uniform27 and127 have a shared period dividing126; common optimal mean 7.311350875 bits versus independent joint 12.574392913. The shared tape cost for uniform64 and125 is EXACTLY cost of uniform125 alone, 7.151267108 bits (but independent outputs add 6). Thus the earlier 27/127 and 64/125 number families have a precise finite dyadic/odd clock distinction. These are arithmetic echoes, not a connection proving tournament or prime conjectures.

The model explicitly distinguishes shared randomness from independence; in a stateful game or a proof tool where fresh coins must remain independent, the shared-output coupling is NOT an interchangeable implementation. A source correspondence that counts oracle queries should never be read as a statement about fair-bit complexity or an invitation to correlate independently specified laws.

Exact BigInt rational replay for denominator combinations:
```json
[
 {
  "laws": [
   3,
   5
  ],
  "marg": [
   {
    "numerator": "8",
    "denominator": "3",
    "decimal": 2.6666666666666665,
    "period": 2,
    "pre": 0
   },
   {
    "numerator": "18",
    "denominator": "5",
    "decimal": 3.6,
    "period": 4,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "18",
   "denominator": "5",
   "decimal": 3.6,
   "period": 4,
   "pre": 0
  },
  "jointIndependent": {
   "numerator": "64",
   "denominator": "15",
   "decimal": 4.266666666666667,
   "period": 4,
   "pre": 0
  }
 },
 {
  "laws": [
   3,
   7
  ],
  "marg": [
   {
    "numerator": "8",
    "denominator": "3",
    "decimal": 2.6666666666666665,
    "period": 2,
    "pre": 0
   },
   {
    "numerator": "24",
    "denominator": "7",
    "decimal": 3.4285714285714284,
    "period": 3,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "32",
   "denominator": "9",
   "decimal": 3.5555555555555554,
   "period": 6,
   "pre": 0
  },
  "jointIndependent": {
   "numerator": "38",
   "denominator": "7",
   "decimal": 5.428571428571429,
   "period": 6,
   "pre": 0
  }
 },
 {
  "laws": [
   5,
   7
  ],
  "marg": [
   {
    "numerator": "18",
    "denominator": "5",
    "decimal": 3.6,
    "period": 4,
    "pre": 0
   },
   {
    "numerator": "24",
    "denominator": "7",
    "decimal": 3.4285714285714284,
    "period": 3,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "15304",
   "denominator": "4095",
   "decimal": 3.7372405372405373,
   "period": 12,
   "pre": 0
  },
  "jointIndependent": {
   "numerator": "27592",
   "denominator": "4095",
   "decimal": 6.737973137973138,
   "period": 12,
   "pre": 0
  }
 },
 {
  "laws": [
   3,
   5,
   7
  ],
  "marg": [
   {
    "numerator": "8",
    "denominator": "3",
    "decimal": 2.6666666666666665,
    "period": 2,
    "pre": 0
   },
   {
    "numerator": "18",
    "denominator": "5",
    "decimal": 3.6,
    "period": 4,
    "pre": 0
   },
   {
    "numerator": "24",
    "denominator": "7",
    "decimal": 3.4285714285714284,
    "period": 3,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "15304",
   "denominator": "4095",
   "decimal": 3.7372405372405373,
   "period": 12,
   "pre": 0
  },
  "jointIndependent": {
   "numerator": "3478",
   "denominator": "455",
   "decimal": 7.643956043956044,
   "period": 12,
   "pre": 0
  }
 },
 {
  "laws": [
   27,
   127
  ],
  "marg": [
   {
    "numerator": "320",
    "denominator": "57",
    "decimal": 5.614035087719298,
    "period": 18,
    "pre": 0
   },
   {
    "numerator": "896",
    "denominator": "127",
    "decimal": 7.05511811023622,
    "period": 7,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "621980945299931813756302866844490314888",
   "denominator": "85070591730234615865843651857942052863",
   "decimal": 7.311350875191761,
   "period": 126,
   "pre": 0
  },
  "jointIndependent": {
   "numerator": "16979540408281007738455787473696373258",
   "denominator": "1350326852860866918505454791395905601",
   "decimal": 12.574392912580642,
   "period": 126,
   "pre": 0
  }
 },
 {
  "laws": [
   64,
   125
  ],
  "marg": [
   {
    "numerator": "6",
    "denominator": "1",
    "decimal": 6,
    "period": 1,
    "pre": 6
   },
   {
    "numerator": "322064438840738",
    "denominator": "45035996273705",
    "decimal": 7.1512671082793515,
    "period": 100,
    "pre": 0
   }
  ],
  "common": {
   "numerator": "322064438840738",
   "denominator": "45035996273705",
   "decimal": 7.1512671082793515,
   "period": 100,
   "pre": 6
  },
  "jointIndependent": {
   "numerator": "592280416482968",
   "denominator": "45035996273705",
   "decimal": 13.15126710827935,
   "period": 100,
   "pre": 6
  }
 },
 {
  "laws": [
   24,
   39,
   42
  ],
  "marg": [
   {
    "numerator": "17",
    "denominator": "3",
    "decimal": 5.666666666666667,
    "period": 2,
    "pre": 3
   },
   {
    "numerator": "600",
    "denominator": "91",
    "decimal": 6.593406593406593,
    "period": 12,
    "pre": 0
   },
   {
    "numerator": "45",
    "denominator": "7",
    "decimal": 6.428571428571429,
    "period": 6,
    "pre": 1
   }
  ],
  "common": {
   "numerator": "3011",
   "denominator": "455",
   "decimal": 6.617582417582417,
   "period": 12,
   "pre": 3
  },
  "jointIndependent": {
   "numerator": "25454492810",
   "denominator": "1527099483",
   "decimal": 16.668522970091267,
   "period": 36,
   "pre": 4
  }
 }
]
```
Wrap to 000000 next (25 of 223 cyclic sessions).
