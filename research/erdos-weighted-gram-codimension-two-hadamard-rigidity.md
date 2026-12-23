# Codimension-two weighted sign Gram rigidity at q=2 mod 4

**Proved.** For q>=6, q=2 mod4, a positive weighted bank of m sign rows in {+1,-1}^q with exact identity column Gram must have m>=q+2. At m=q+2 every weight is 1/(q+2), and the rectangular sign matrix completes by exactly two further sign columns to an ordinary Hadamard of order q+2. Conversely deleting two columns of any such Hadamard gives this bank. Thus the seemingly weaker positive weighted feasibility at the first possible size is exactly equivalent to the corresponding Hadamard existence question. It does not establish existence at new orders.

This extends the odd-q corank-one weighted rigidity and local one-bit lift Gram budget in today's discussion. Exact sign Gram and random collision-signature recovery are different oracles.

## 1. Orthogonal complement and parity classes

Let r_i in {+1,-1}^q be the rows and w_i>0 their weights, sum w_i=1, with sum_i w_i r_i r_i^T=I_q (regard r_i as a column in this equality). The m by q matrix F with rows sqrt(w_i) r_i^T has orthonormal columns. Complete by an m by k matrix U with orthonormal columns, k=m-q, so FF^T+UU^T=I_m. Define v_i=U_i/sqrt(w_i) in R^k and t_i=||v_i||^2. Then
    w_i=1/(q+t_i),
    v_i dot v_j=-r_i dot r_j for i!=j,
    sum_i w_i v_i v_i^T=I_k.
Since q=2 mod4, divide rows into two parity classes by product of their sign entries. Same parity implies row dot product =2 mod4, so |v_i dot v_j|>=2. Opposite parity implies row dot product =0 mod4, so |v_i dot v_j| is either zero or >=4. This works without choosing any row or column normalization. It also allows repeated rows: no distinctness assumption is used.

## 2. The class mass lemma

For any same-parity class of n>=2 rows, t_i t_j>=4 for all distinct i,j. Consequently its total weight is <=n/(q+2), with equality forcing every t_i=2. Proof: let t=min t_i. If t>=2 it is immediate. If 0<t<2 then every other t_j>=4/t. The weight sum is at most
    f(t)=1/(q+t)+(n-1)t/(qt+4).
On 0<t<=2 it is strictly increasing for q>2, n>=2. Indeed qt+4<=2(q+t), and
    f'(t)=-1/(q+t)^2+4(n-1)/(qt+4)^2>0
for t<2. Thus f(t)<f(2)=n/(q+2). A zero t is impossible in a class of size at least two. A singleton class simply has weight <=1/q.

Rank forces m>=q; m=q would give a square Hadamard and is impossible for q=2 mod4, q>=6 (normalize first row, then two further orthogonal balanced rows would require q divisible by4). At m=q+1 the two class bounds sum to <=(q+1)/(q+2)<1 unless one class is singleton. In that case they sum to <=1/q+q/(q+2)<1. Thus m=q+1 is also impossible.

## 3. At m=q+2, singleton parity classes cannot occur

Now k=2. If each parity class has at least two rows, their bounds sum to 1, forcing equality in both. If one class is empty the same bound forces all t=2, and all v_i are parallel up to sign, contradicting sum w_i v_i v_i^T=I_2. We must exclude a singleton class, say row 0.

### Nonzero singleton complement

If v_0!=0, it must have some nonzero dot with a row j in the other class. Otherwise the complement frame equation applied to v_0 implies w_0 t_0=1, impossible since w_0=1/(q+t_0). Opposite parity implies t_0 t_j>=16. Write t=t_0>0. Removing j from the other class leaves q same-parity rows, so
    sum w <= q/(q+2) + 1/(q+t) + 1/(q+16/t) < 1.
The strict inequality follows after adding the latter two fractions and comparing to 2/(q+2): the difference between cross-multiplied right and left is (q-2)(t+16/t)-4q+32>0, using t+16/t>=8. Contradiction.

### Zero singleton complement (the exceptional case not covered by Cauchy alone)

If v_0=0, w_0=1/q, and the other q+1 rows in the large parity class have total weight S=(q-1)/q. For any such i the complement frame equation yields
    t_i = sum_j w_j (v_i dot v_j)^2
        >= w_i t_i^2 + 4(S-w_i).
Using w_i=1/(q+t_i) gives (q-4S)t_i>=4(qS-1). Substitution yields t_i>=4q/(q-2) for EVERY row in that class. Hence
    S <= (q+1)/(q+4q/(q-2))
      = (q+1)(q-2)/(q(q+2)) < (q-1)/q = S,
contradiction. This closes the only zero-complement exception.

## 4. Completing the actual two sign columns

Both parity classes have size at least two. All t_i=2 and all weights are 1/(q+2). Within each class |v_i dot v_j|>=2 and norms sqrt2, so every v_i in that class is parallel or antiparallel. Across classes dot products are multiples of4 of magnitude <=2, hence are zero. The frame identity makes their two lines orthogonal and also forces each class to contain exactly (q+2)/2 rows. Rotate the two orthogonal unit lines to (1,1)/sqrt2 and (1,-1)/sqrt2. Then the rotated v_i are literally two-entry sign rows, and U has those rows divided by sqrt(q+2). So the completed orthogonal matrix, multiplied by sqrt(q+2), is a square sign matrix with orthogonal columns, i.e. a Hadamard. No extra rows, nonuniform weights or real-valued columns are needed.

For n a positive multiple of4 with n>=8, Hadamard(n) is therefore equivalent to existence of a positive weighted sign frame of n-2 orthogonal columns on n rows. A search over weights at that size cannot evade Hadamard by discovering a nonuniform bank. In the one-bit sharp forest lift observer, arbitrary prescribed sign patterns across the q exits are available; hence this is an exact local Gram cost iff Hadamard(q+2) exists. At q=18,22,30 the known orders 20,24,32 give budget20,24,32 respectively; the proof is about exact identity Gram for those q exit columns, not the approximate Hadamard sign-matrix problem at q itself.

## 5. Independent exact construction replay

Generated Paley Hadamards of orders 8,12,20,24,32 (prime p=n-1, core chi(j-i)-I, all-one border) and Sylvester orders16,64. Deleted every unordered pair of columns. For each resulting rectangular matrix, verified the row parity classes are equally sized, and every off-diagonal partial row dot equals the negative dot of its deleted two signs, with absolute value2 iff same parity. Exact checks:
    q   m    deletion patterns   row pairs
    6   8      28                  784
    10 12      66                 4356
    14 16     120                14400
    18 20     190                36100
    22 24     276                76176
    30 32     496               246016
    62 64    2016              4064256
3192 patterns, 4442088 row-pair checks, all passed. The necessity proof above is independent of these constructions.

## 6. Historical routes

- [Gilbreath complement-paired crown saturation](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/research/gilbreath-robust-crown-complement-paired-saturation-hadamard.md) already forces a square Hadamard at a particular antipodal witness bound. Here the weighted forest Gram is a different observer, and corank two still forces ordinary unweighted completion.
- [November seven-sphere signature simplex/Fano line code](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/05-knowledge/results/sevensphere_anticomplementary_signature_simplex_20261107.md) distinguishes equicentric signatures from skew-Hadamard existence. The two parity classes here are genuine complementary geometric lines, giving the two missing signs by a 45-degree rotation. This says nothing about skewness of the completed Hadamard.
- [THM-2501 signed complete-graph C4/Gram energy parity](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/04-computation/switching_fourth_moment_signed_c4_gram_thm2501.py) retains row-correlation parity in a Gram floor. Here the more precise even dot mod4 split drives the strict weighted lower bound and handles the singleton parity obstruction.
- The live one-bit Gram inverse of the [invisible binary seam](https://github.com/eliottcassidy2000/math/commit/28ed4b096d3b40d98ccaae0d462e0cec63465ac8) therefore has a genuine algebraic sample-size gate even though cheaper random signatures recover branch partitions. This is a restricted exact-frame theorem, not a general Hadamard existence proof or prime-gap theorem.
