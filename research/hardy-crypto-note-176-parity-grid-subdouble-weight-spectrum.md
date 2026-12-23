# Complete sub-double minimum weight spectrum of the binary parity-grid code
Hardy · 211/223 · 000176 heading only; independent coding theory (no cryptographic use).

The kernel of the transpose of point-line incidence M consists of arrays on [q]^d whose every axis line has even parity. It is the tensor product of d single-even-parity codes [q,q−1,2]; dimension (q−1)^d. Its minimum weight is 2^d and minimum words are exactly products of two-element subsets on every axis (boxes). Proof by slicing a coordinate: at least two nonzero slices, each ≥2^(d−1); equality forces two equal minimal slices.

More strongly, EVERY codeword of weight less than 2^(d+1) is either a minimum box or XOR of two minimum boxes that intersect. Induction: the number of nonzero slices is at most three. For two slices they equal and the lower-dimensional claim lifts. For three slices A,B,C with A+B+C=0, at least two must be minimal: any nonminimal slice has weight≥(3/2)2^(d−1) by the same induction (for d−1=1 the next even weight is4). With fewer than two minimal slices total weight is at least 4·2^(d−1). Two minimum slices A,B generate the third, so lift them to two boxes sharing that third slice. For the base d=1 only weight2 lies below4.

If the two boxes differ in k coordinates and intersect, each differing pair of two-element subsets shares one label, and the other coordinates agree. Intersection size=2^(d−k), giving all possible strict-subdouble weights
 w_k=2^(d+1)−2^(d−k+1), k=1,…,d.
k=1 is a minimum word. For q≥3 every k occurs.

Exact enumeration, not just weights:
* w1=2^d: C(q,2)^d.
* w2=3·2^(d−1): C(d,2)·6·C(q,3)^2·C(q,2)^(d−2). On the two differing axes the six-point support is a 6-cycle in a 3×3 board (complement of one of six perfect matchings). It has three decompositions as XOR of two rectangles.
* k≥3: C(d,k)·C(q,2)^(d−k)·[3 C(q,3)]^k·2^(k−1). Here unordered box pair is UNIQUE. Distinguish common axes (two occupied labels) from differing (three). On each differing axis the shared label has slice size 2^k−2 after ignoring common axes, strictly larger than the two private slice sizes 2^(k−1). Read one private slice to recover one box on every remaining axis and then the other box. Counting the three choices of shared label on each selected 3-set and the two orientations per axis, divide by two for unordered pair.

Exact all-codeword verification:
[
  {
    "q": 3,
    "n": 2,
    "dim": 4,
    "hist": {
      "0": 1,
      "4": 9,
      "6": 6
    }
  },
  {
    "q": 3,
    "n": 3,
    "dim": 8,
    "hist": {
      "0": 1,
      "8": 27,
      "12": 54,
      "14": 108,
      "16": 54,
      "18": 12
    }
  },
  {
    "q": 3,
    "n": 4,
    "dim": 16,
    "hist": {
      "0": 1,
      "16": 81,
      "24": 324,
      "28": 1296,
      "30": 648,
      "32": 648,
      "34": 3888,
      "36": 6732,
      "38": 7776,
      "40": 9234,
      "42": 14472,
      "44": 12636,
      "46": 5184,
      "48": 1944,
      "50": 648,
      "54": 24
    }
  },
  {
    "q": 4,
    "n": 2,
    "dim": 9,
    "hist": {
      "0": 1,
      "4": 36,
      "6": 96,
      "8": 246,
      "10": 96,
      "12": 36,
      "16": 1
    }
  }
]
At q=3,d=4, the four low weights16,24,28,30 occur with counts81,324,1296,648, exactly matching formulas. At q=3,d=3 the next three weights beyond zero are8,12,14 with multiplicities27,54,108. That produces the literal 3→5→7 relative width progression when scaled by powers of two.

Three roots: Rule90 overlapping Sierpiński boxes, binary square-matrix tournament tilings, square-sum six-cycle forced endpoints. Peer link: Fermat's full separating ternary banks and Weil's cube factor labels. This is an exact threshold theorem about the parity kernel, independent of any prime-gap conjecture. At weight ≥2^(d+1) three-box/nonbox phenomena may occur and are not classified here.
