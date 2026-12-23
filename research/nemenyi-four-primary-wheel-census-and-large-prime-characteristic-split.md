# Exact four-primary wheel census and a large-prime characteristic-two split

## Normalized prefix enumeration

For scalar squarefree modulus M, a minimal successful list means its full sum is a unit but no proper subset is a unit. Multiply by the inverse of the total, making the total 1 modulo M. Put

    A = {x mod M : gcd(x,M)>1 and gcd(1-x,M)>1}.

A multiset of n-1 rows is the prefix of a normalized minimal n-row success iff EVERY nonempty subset sum belongs to A. In one direction each nonempty prefix subset and its complement in the full list fail. Conversely append 1 minus the prefix total. Subsets not containing this final row are the nonempty prefix subsets; a proper subset containing it is the complement of a nonempty prefix subset. All fail, and the total is 1. In particular zero is not in A; a repeated zero sum cannot hide in the prefix.

An exact finite search therefore keeps the reachable-residue mask S (initially {0}), and chooses the next sorted row a in A iff S+a is a subset of A. Replace S by S union (S+a), recurse at that same or later sorted index. This is exhaustive; no pruning is based on a guessed length. Each accepted node is a prefix certificate.

Counts of sorted prefixes at every positive length (trailing zeros mean exhaustion):

    M       |A|   length2  length3  length4  length5  length6
    30       14        38        4        0        0        0
    210     114      3240    13246     2195       30        0
    330     170      6584    27866     4963       30        0
    390     198      8688    37464     7194       30        0
    462     222      9912    40624     5820       30        0
    770     290     14344    52522     5474       30        0
    510     254     13760    61556    13850       30        0
    546     258     12904    53462     8109       30        0
    570     282     16728    76178    18475       30        0
    690     338     23528   110894    30819       30        0
    1155    330     16326    52910       90        0        0
    1365    378     20694    67214       90        0        0
    1785    474     31014   101534       90        0        0

Thus all nine tested four-prime wheels containing 2 have exact maximum SIX; the three tested all-odd wheels have exact maximum FIVE. This independently verifies the 210 answer and the first two higher witness exclusions for eleven additional wheels, not all prime quadruples. Examples on all-odd 1155: (10,186,320,320,320), total 1156; on 210: (7,119,119,119,119,148), total 631. On 510,546,570,690 the 30 extremal prefixes yield 12 distinct normalized full multisets; on the three all-odd wheels the 90 yield 30. At 210 and 330 those 12 multisets split evenly between multiplicity profiles (5,1) and (4,1,1); at 1155 the 30 split 6/18/6 between (4,1), (3,1,1), (2,1,1,1). These counts are finite observations. Prime-power heights do not affect the top scalar support test.

Replay (JavaScript BigInt, increasing row order, no dependence on previous proofs):

    function census(M) {
      const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
      const full=(1n<<BigInt(M))-1n;
      let A=[],am=0n,counts=[];
      for(let x=0;x<M;x++)
        if(gcd(x,M)>1 && gcd(1-x,M)>1) {
          A.push(x); am|=1n<<BigInt(x);
        }
      function dfs(S,i,n) {
        counts[n]=(counts[n]||0)+1;
        for(let j=i;j<A.length;j++) {
          const a=BigInt(A[j]);
          const T=((S<<a)&full)|(S>>BigInt(M-A[j]));
          if(!(T&(full^am))) dfs(S|T,j,n+1);
        }
      }
      dfs(1n,0,0); return counts;
    }

## An exact analytic infinite subfamily

For r primary shores, the universal exponential-delta ceiling n<=2^r-1 follows in a few lines: choose one additive character per top layer detecting the total; product of (1-character of subset sum) is nonzero at only the full cube corner. Its expansion has at most 2^r product terms, all factors (1,z) with z!=0. Slice at 1 minus z times slice at 0 kills at least one term while preserving a nonzero delta on the remaining bits. Induction requires at least n+1 terms.

Set N=2^r-1 and H_N=(N+1)^((N+1)/2)/2^N. If a prime p>H_N, then EVERY 0/1 matrix with at most N columns has the same rank over F_p and Q: any nonzero square minor of order k<=N is bounded by (k+1)^((k+1)/2)/2^k (border by ones, replace entries 0/1 by +/-1, and use row-norm determinant bound), which is increasing for k>=1. In a minimal list, let Z_p be the collection of subset indicator rows whose p-component sum vanishes. The all-one vector is not in their row span over F_p since the total is nonzero. The same holds over Q for p>H_N by equality of ranks of Z_p and Z_p augmented by the all-one row. Hence a homogeneous rational linear form L_p exists vanishing at ALL these subset indicators but not at the full corner. Vector-valued layers reduce by choosing a scalar linear functional detecting their nonzero total; the lifted form only needs to vanish wherever the original vector sum vanished.

**Theorem A:** If all r primes exceed H_N, the sharp maximum is r. For a minimal witness product P=product_p L_p is degree r and equals a nonzero delta on the Boolean cube. Its unique multilinear representative has degree n, so n<=r. Equality from one row active on each separate shore.

**Theorem B:** If one prime is 2 and each other prime exceeds H_N, the sharp maximum is 2r-2 for r>=2. Write ell=r-1. Choose a linear functional on the F2 layer detecting the total. Let A be the active rows of that functional, a=|A| necessarily odd. With sign coordinates y_i=(-1)^x_i, the product of the ell lifted forms P(x), degree <=ell after multilinearization, times (1-product_{i in A} y_i) is a nonzero delta. In the Fourier character index cube, its support lies in the union of Hamming balls of radius ell centered at empty and A. Delta has nonzero Fourier coefficient at EVERY index, so the balls must cover the cube. The maximum over indices of the minimum distance to these centers is exactly n-ceil(a/2) (include all complement indices and split A as equally as possible). Hence n<=2ell+1.

If n=2ell+1, covering forces a=n. Restrict P to the odd-parity half cube. It vanishes at every point there except the full corner and is nonzero there. The characters with index sizes <=ell give a basis of functions on this half cube: their complementary partners have size >=ell+1 and differ by a minus sign on that half. Orthogonality forces the Fourier coefficients of P in this basis to be P(1)*(-1)^|S|/2^(n-1). At x=0 (all y_i=+1), this predicts

    P(0) = P(1)/2^(2ell) * sum_{k=0}^ell (-1)^k binom(2ell+1,k)
         = P(1)/2^(2ell) * (-1)^ell binom(2ell,ell) != 0.

But P is a product of homogeneous forms and P(0)=0. Contradiction. Thus n<=2ell.

Sharp construction: one row b and 2ell-1 identical rows a. At prime 2 take a=1,b=0. At one odd shore take a=0,b=1. At the remaining ell-1 odd shores j=1,...,ell-1 take a=1,b=-(2j-1). Any subset omitting b fails the zero-a shore; a subset including b with even a-count fails the parity shore; odd a-count <2ell-1 fails one of the remaining shores. Full count succeeds because p>2ell, so all differences 2(ell-j) are nonzero. This construction uses only scalar layers, hence establishes sharpness also with arbitrary vector layers allowed.

For r=4, H_15=131072. Thus the exact answer is FOUR on all sufficiently large odd primes, and SIX when 2 is present with three primes greater than 131072. This is genuinely an infinite characteristic split, complements the small 210 wheel census, and does not settle intermediate prime choices. The cutoff is a safe determinant bound, not claimed optimal.

## Historical roots and scope

- [Repunit quartet 27/41/1009](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md): independent congruence and order columns must retain one marked subset.
- [Inverse-totient support exchange](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/inverse-totient-support-exchange/archive-notes.md): a local repair need not be compatible across prime shores; the A-mask checks every inherited subset simultaneously.
- [Coupled denominator rays](https://github.com/eliottcassidy2000/math/commit/6a6c0a279eb4fb4de5f9745cde4c4a675d0836e3): continuous rank and finite phase data differ; rational rank lifting explicitly specifies when the finite characteristic disappears.

The peer hypercube edge-cover ceiling and Jacobsthal examples motivate these results, but the determinant/Fourier argument and prefix census are independent. No assertion about Fermat prime finiteness or global absolute shtuka follows.
