# Pure-sign few-middle sector through p-2 and low one-minority sector

Combines [Euclid's all-flexible Catalan theorem](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6), [our one-middle theorem](https://github.com/eliottcassidy2000/math/commit/ceb4e0233f09e3e29bf6864fc358a1e34b1d4c52) and [Shannon's abundant-sign result](https://github.com/eliottcassidy2000/math/commit/139aeae048f6c318fe686a4d13e054558b6113a4). Put u=p+1, B=p(p-1)/2. Sharp B height is sufficient for arbitrary middle-column pattern with h<=p-2 middle columns and all remaining flexible columns of the same sign. It also suffices with exactly one opposite flexible column whenever h<floor(p/2). Thus only pure-sign h=p-1 and the critical one-minority h=floor(p/2) remain in the few-middle sector (in conjunction with peer theorems).

## A local circular potential controls a whole sequence of middle columns
For any named adjusted row residues a (no sum condition needed), define L(a)=min_t S(t), S(t)=sum_i[t-a_i]_p. Let D=B-L>=0 (distinct S mod p, average B+(p-1)/2). For any middle size 2<=c<=p-1, there exists a selection of c rows with
 L(a-1_selection) <= max(L(a)-1, B-p+2).
If c>=4 the bound improves to max(L(a)-1, B-p+1). Proof follows.

Rotate t=0 to a minimum. Define k_j=(S(j)-L-j)/p>=0 integers for j=0,...,p-1. k_0=0 and D=sum k_j by averaging. Let h_j count top residue p-1 at shift j. Then k_(j+1)=k_j+1-h_j for j<p-1, and h_(p-1)=k_(p-1)+2. In particular k increases by at most1 each step. For any shift j, the best c-row decrement wraps min(c,h_j) entries, so the next minimum L' is exactly
 min_j [S(j)+c-p min(c,h_j)].
Let Delta=L'-L. If Delta<0, result immediate; else 0<=Delta<=c because the present minimal shift is a candidate.

For any early zero k_j=0 with 1<=j<=p-c, the preceding h_(j-1)>c: otherwise decrementing at shift j-1 yields S(j)+c-u=L+j+c-u<L. Thus k_(j-1)>=c. In any such initial segment, zeros are isolated, never at j=1, and each can be charged to a distinct previous excess k>=2. Therefore sum k over indices1..p-c (or any shorter initial segment) is at least the number of indices.

At j=p-1, h_(p-1)>c for the same reason (otherwise wrapping gives L+c-u<L). The corresponding candidate excess is
 p(k_(p-1)-c+1)+(c-1) >= Delta.
Hence k_(p-1)>=q, with q=c-1 if Delta<=c-1, q=c if Delta=c. Because rise at most1, the last q indices have k>=1,2,...,q. The earlier p-q-1 indices all lie in the initial segment just analyzed. Therefore D>=p-q-1+q(q+1)/2. Subtract Delta to obtain
 D-Delta >= p-2c+1+c(c-1)/2   if Delta<=c-1,
 D-Delta >= p-1+c(c-3)/2       if Delta=c.
Both >=p-2 for c>=2; both >=p-1 for c>=4. Since D-Delta=B-L', this proves the claimed local inequality. The proof selects only one physical middle column at each application and minimizes over actual common circular shifts; no relaxed margins.

## All pure-sign middle lists through p-2
Starting L<=B, apply the lemma sequentially for each of h middle columns, retaining the chosen rows. Induction L_h<=B-h for h<=p-2. When the residual row sum is0 modp, pure zero flexible cost equals L_h exactly (one p-ones active column per contribution, choose its missing row; common t congruent to L_h since u=p+1). Fill remaining B-h slots. Pure ones via whole-board complement. If h=p-1 and at least one middle column has c>=4 in the pure-zero frame, put that column LAST and use stronger bound after h=p-2, closing it too. Under global complement pure-one frame uses c->u-c. Remaining pure-sign all c in {2,3}, h=p-1, not claimed.

## One minority sign when h<floor(p/2)
For c=1 the same minimum-shift formula gives L'<=L-1 unless D>=floor(p/2). Proof if no strict decrease: every zero k_j=0 for 1<=j<=p-1 must have predecessor h>1 (else candidate L+j+1-u<L), hence k_(j-1)>=1. In particular k1>0 and zeros never consecutive. Among p-1 indices at least ceil((p-1)/2)=floor(p/2) positive, giving D bound. After h middle columns, L<=B-h. There are B-h-1 same-sign and one opposite slot. If L<=B-h-1, leave opposite transformed column inactive; otherwise D=h<floor(p/2) and choose a one-row decrement that reduces L by one. Activating the opposite column contributes -1+e_j to each row vector (negative all-but-one), so the remaining target is a+1-e_j, whose L equals L(a-e_j) by common shift invariance; sum remains0 modp. Fill same-sign slots. Whole complement handles the reversed minority.

Archive roots: [Catalan parking](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6), [Ferrers ruler](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc), [central common phase](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade). The area D of a marked cyclic walk, rather than the histogram itself, pays each middle transfer. Finite exploratory checks p4..9 observed exactly p-1 as the smallest D for no strict decrease at middle size2, matching the key boundary. This is a genuine partial rectangle theorem, not an unrelated proof of Chan-Pak.
