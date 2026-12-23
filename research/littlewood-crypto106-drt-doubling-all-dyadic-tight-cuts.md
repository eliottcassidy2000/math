# Recursive doubling lifts every tight cut; all dyadic factor pairs coexist

Ordered session 147/223, manifest directory 000106 (pinned crypto-notes manifest a9d52cd52f439085d5bcb306a8c318cd258878e9), manifest only. Independent DRT construction extending 105's triangle cut and 104's skew-area equality.

Let H be normalized skew Hadamard, with induced DRT order n=N-1. Suppose A→B is a tight cut, |A|=a, |B|=b, n=ab+a+b. Form D(H)=[[H,H],[-H^T,H^T]] as in 105. In its induced tournament take
A' = A in first block ∪ A in second block ∪ {N},
B' = B in first block.
Then every A' beats every B'. Indeed top A has original arcs, bottom A to top B has -H^T=H off diagonal, and bottom distinguished N beats every first-block nonzero vertex because -H[j,0]=+1. The sizes are a'=2a+1, b'=b. New order n'=2n+1=(2a+1)b+(2a+1)+b, so the new cut is tight again.

**Dyadic saturation theorem.** Start with skew Hadamard order4 and repeatedly double to order 2^L. In the resulting DRT of size 2^L-1, EVERY arithmetically possible tight cut size pair
(a,b)=(2^i-1,2^(L-i)-1), 1<=i<=L-1,
occurs with that orientation. Indeed begin at the intermediate tournament of size 2^(L-i+1)-1, choose any singleton and all its outneighbors (a0=1,b=2^(L-i)-1), then lift it i-1 times. Conversely 104's identity n+1=(a+1)(b+1) forces exactly these dyadic factor pairs.

In particular the twice-doubled Paley31 tournament at127 has BOTH nontrivial tight size pairs (3,31) and (7,15) in addition to singleton pairs. Paley127 has neither (104), though its pairwise signed Gram is identical. The four-vertex construction of 105 was only the first rung of this large dyadic cut ladder.

Every fixed intermediate singleton gives a distinct lifted marked A' (its first-block trace recovers it). Thus for each i there are at least 2^(L-i+1)-1 distinct oriented tight cuts of that shape in the dyadic saturation tower. This is a lower bound, not an exact total census. The nested first-block embeddings provide an explicit recursive certificate.

Three roots: 127 Mersenne rung and overlapping Sierpinski doubling, older tournament 3+1 and 7+1 marked seams, and Moore/Paley spectral indistinguishability versus named combinatorial structure. The theorem fills every allowed factor pair at the dyadic orders, not a classification at arbitrary Hadamard orders or a proof of a general open conjecture.
