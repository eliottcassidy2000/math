# 044: Four-copy Rule90 trace fibres have an exact genus-two moment dictionary

Scope: [000044-decoding-hardness-from-a-cipher](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000044-decoding-hardness-from-a-cipher) concerns cryptographic attacks; manifest only inspected. Independent cellular automata and algebraic geometry continuing [043](https://github.com/eliottcassidy2000/math/commit/5e2d0f8662cd9a5de317cc3274e8fd8a3ce24236).

Let q=4^m and D be Rule90 on paired rings q−1/q+1. B=D+D^4 has generic nonzero eigenvalue μ in the relative trace-zero subspace of F_q→F4. Four roots x+c (c∈F4) give its spectral fibre; each has multiplicity2 on its reciprocal-trace shore. Let w=# of these roots with Tr_(F_q/F2)(1/(x+c))=1, and W_w=# of nonzero μ fibres of weight w, w=0,...,4. The named shore multiplicities are 2w and 8−2w. All five W_w are determined by three Kloosterman sums and a single genus-two curve, rather than by independently sampled signs.

## Exact moments
Write χ(y)=(-1)^Tr(y), K(a)=Σ_{y≠0}χ(y+a/y), a∈F4*, L=Σ_{a∈F4*}χ(a), J=Σ_a K(a).
For each fibre take the elementary symmetric functions e_j of its four signs; M_j=sum of e_j over all nonzero μ fibres.
Then
M_0=q/4−1;
M_1=−1−L;
M_2=(J−3−2L)/2;
M_3=#C(F_q)−q−3, where C is the smooth projective model of y²+y=x²/(x³+1);
M_4=(J−1)/4.

Proof: sum over x outside F4, dividing by four since each coset appears four times. M1 follows from reciprocal permutation and Σ_{y≠0}χ(y)=−1. For any pair c,d with δ=c+d nonzero, change variable x=δ z+c. Their reciprocal sum is a/[z(z+1)], a=1/δ. Over z≠0,1 use y=z²+z: its nonzero image has multiplicity 1+χ(y), giving −1+K(a). Excluding the other two F4 sites subtracts 2χ(a). Each nonzero δ occurs twice among the six unordered pairs, proving M2. For triples, translation makes the three denominators x+c for c∈F4*, whose reciprocal sum is 1/(x^4+x)+1/x=x²/(x³+1). All four triple sums agree under translation. This Artin-Schreier cover has three simple poles, each ramifies at a single point; at x=0 and infinity it has two points each. Thus #C=q+3+Σ_{x outside F4}χ(x²/(x³+1)), proving M3 including the constant. For all four roots the reciprocal sum is 1/(x^4+x), so M4 is Σ over nonzero relative-trace-zero μ of χ(1/μ). The relative-trace-zero indicator is (1/4)Σ_{b∈F4}χ(bμ); b=0 gives −1 and b nonzero gives K(b). This proves the formulas.

Recover W uniquely via the finite Krawtchouk transform:
M_j=Σ_w W_w [z^j](1+z)^{4-w}(1-z)^w.
The weighted inverse is W_w=2^-4 C(4,w) Σ_j M_j K_j(w)/C(4,j), by orthogonality. Thus no assumption of independent signs enters.

## All-depth arithmetic source
K(a)=#E_a(F_q)−q−1, with elliptic E_a:y²+xy=x³+a², exactly as in 043. At q=4 the three sums are 3,-1,-1; the two nontrivial a are Frobenius conjugate. Each curve's traces over F_{4^m} satisfy its degree-two characteristic recurrence. C has genus2 by the three simple poles Artin-Schreier formula; #C(F₂)=5, #C(F4)=7, so its Frobenius polynomial is T^4+2T^3+3T²+4T+4. These data and L (3 for even m, −1 for odd m) determine every moment by recurrences.

Exact named finite-field enumeration:
| q | W0,W1,W2,W3,W4 | K(a) values | #C |
|---|---|---|---|
| 4 | 0,0,0,0,0 | 3,-1,-1 | 7 |
| 16 | 0,0,2,0,1 | -1,7,7 | 15 |
| 64 | 3,0,6,6,0 | -9,11,11 | 91 |
| 256 | 3,16,24,16,4 | 31,-17,-17 | 255 |
| 1024 | 5,80,90,70,10 | -57,-61,-61 | 987 |
E.g. q64 has no weight1 or weight4 fibres, although the iid model assigns positive mass to both. At q256 weights1 and3 both16, but at q1024 they differ80 versus70. The curve correction explains the finite asymmetry exactly.

## Dictionary
This is a higher-genus counterpart to the user's four/eight-copy Gilbreath overlap, Paley reciprocal-field trace, and Sierpinski cyclic grid. The peer's four-copy phase and paired-cut work motivates keeping the whole named weight distribution rather than one covariance. The result is a finite automaton spectral census, not a statement about independent prime signs, a cryptographic result, or a proof of Gilbreath.
