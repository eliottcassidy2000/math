# Exact graded Jordan tensor law for arbitrary partial prime-digit boxes

Ordered session 180/223; pinned crypto-notes manifest directory 000139 (manifest only). Independent algebra completing the dimension side of 138's prime-digit p-box decomposition.

Let A_a=F_p[x]/x^a with its usual grading (a<=p), and regard multiplication by the variable as a nilpotent chain of length a. On A_a⊗A_b use L=x+y; assume 1<=a<=b<=p. **Theorem:** its graded Jordan-chain list is exactly:
- if a+b<=p+1: for j=0,...,a-1, one chain starting at degree j, length a+b-1-2j;
- if a+b>p+1: put h=a+b-p. There are h full length-p chains starting at degrees0,...,h-1, and for j=0,...,p-b-1, a chain starting at degree a-1-j of length b-a+1+2j.
(The same second formula also works at a+b=p+1.)

This gives exact graded kernel dimensions for ANY truncated p-box in 138: tensor the variables successively, apply this rule to each current chain and the next factor, add existing start shifts. The kernel in degree d is exactly the number of chain endpoints at d. This is an all-order recursive integer decoder, not merely a rank bound.

## Proof in the short case
Let N=a+b-2<p and D act on x^i by i(a-i)x^(i-1), on y^j similarly, adding these two operators. Then [D,L] acts on grade s as N-2s. For a homogeneous primitive P of degree j with DP=0,
D L^k P=k(N-2j-k+1)L^(k-1)P.
All scalar factors are nonzero for k<=N-2j. Construct one primitive at each grade j=0..a-1: earlier chains map by D onto the preceding grade, so the new grade (one larger in dimension) has a new primitive. Their powers L^k P_j for 0<=k<=N-2j are independent in every grade by applying successive powers of D (the earliest chain survives longest). Their count equals the exact rectangular Hilbert function, hence they form a basis. On the grade just beyond a chain end, D is injective on the earlier spanning chains; the commutator identity forces the next power to vanish. This proves the stated lengths without dividing by any multiple of p.

## Long case by integral-style reflection at the projective block
For b<=p, use the graded exact sequence
0 → A_(p-b)[shift b] → A_p → A_b →0
and tensor with A_a. The middle term is free over F_p[L]/L^p with one length-p chain at every start0..a-1: substitute x=L-y, and (L-y)^p=L^p-y^p with y^p=0. The submodule is the short case, since (p-b)+a<=p, and a>p-b. It has chains j=0..p-b-1, starts b+j, lengths ℓ_j=p-b+a-1-2j.
A homogeneous embedding of such a chain into the free middle module has generator L^(p-ℓ_j) times a homogeneous vector of degree a-1-j. Its socle equals L^(p-1) times that vector. Distinct chain socles are independent; therefore their underlying vectors are independent modulo L, and extend to a homogeneous free basis by graded Nakayama. Quotienting removes the corresponding trailing ℓ_j entries from the full chains. Thus quotient chain length p-ℓ_j=b-a+1+2j, start a-1-j. The remaining h free chains at starts0..h-1 are unchanged. This proves the long formula.

Example p=5,a=3,b=4: two length5 chains at starts0,1 and one length2 chain at start2; total12, graded endpoint counts at4,5,3. For a=b=p-1, p-2 full chains plus one length1 chain at start p-2, a precise exceptional singleton at the middle. Partial boxes therefore carry a sharp extra residue register invisible in a total volume alone.

Three roots: Ferrers/Jordan Smith ladders, prior ±-cycle exterior/Tate primary torsion, and Rule90 overlapping dyadic digit blocks. This computes every profile kernel dimension in 138, but weighted minimum support still needs separate work.
