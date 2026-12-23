# CLOSURE of remaining few-middle sectors via two-unit circular potential

Extends [previous one-unit lemma](https://github.com/eliottcassidy2000/math/commit/daa860839e8a6cc9b6655276cd26681fdcb771a4) and [Shannon's all-rich-sign sector](https://github.com/eliottcassidy2000/math/commit/139aeae048f6c318fe686a4d13e054558b6113a4). The remaining pure-sign and critical-minority-one cases are both CLOSED at B for p>=8. Together with the peer's established h>=p and rich-sign sectors (and the flexible-only theorem), this proves the full arbitrary-residue short-side rectangle threshold for p>=8. The pure-flexible all-zero witness gives necessity. Peer reports cover p4..7 by finite census (not rerun in this note). p3 has a genuine failure at B and the universal B+floor(p/2) theorem supplies upper B+1.

## Sharper single-middle lemma
For any p+1 residue tape, L(a)=min_t sum[t-a_i]_p, D=B-L; after choosing c entries to decrement (2<=c<=p-1) there exists output with
 D' >= min(D+2,p-2).
This strengthens our earlier min(D+1,p-2). Only new case to inspect in the previous proof is Delta=L'-L=-1: if <=-2 done, if >=0 previous area bound gave D'>=p-2.
Reuse k_j=(S(j)-L-j)/p with k0=0, sum k=D, rises at most1, and h_j top multiplicity. As before L'=min_j[S(j)+c-p min(c,h_j)]. At last shift j=p-1 if h_(p-1)<=c the candidate excess is c-u<=-2, impossible since Delta=-1. Thus h>c, and p(k_(p-1)-c+1)+c-1>=-1 forces k_(p-1)>=c-1 (if k<=c-2 then <=-p+c-1<=-2). Last c-1 entries have k at least1,...,c-1. For a zero k_j=0 with 1<=j<=p-c-1, preceding h>c too: otherwise candidate excess j+c-u<=-2. Hence predecessor k>=c>=2. Charge each such zero to its distinct previous excess inside the same early interval (j=1 impossible). Therefore
 D >= p-c-1+c(c-1)/2 >= p-2,
and D'=D+1>=p-1. The one index j=p-c between charged prefix and forced suffix is nonnegative and may be discarded. This proves the stronger two-unit lemma. No new condition on c or residue sum.

Iterating gives D_h>=min(2h,p-2) for any sequence of h middle columns.

## Minority-one critical case
At h=floor(p/2), p>=8, this lower bound gives D_h>=p-2>=h+1. Hence L<=B-h-1 and the B-h-1 majority slots ALONE suffice (leave the opposite transformed slot inactive). Together with previous low and peer high cases all minority-one h close.

## Pure-sign final case
For h=p-1, previously proved unless all middle c in {2,3} (after complement to zero-flexible frame). Combine ANY two of those middle columns as a single virtual column containing c_1+c_2 distinct selected rows, size C=4,5,6<=p-1. Choose and assign all the other h-2=p-3 middle columns using stronger lemma; D>=min(2(p-3),p-2)=p-2. Apply previous stronger c>=4 inequality D'>=min(D+1,p-1)=p-1 to the virtual final column. Partition its chosen distinct rows into sizes c1,c2, giving two actual middle columns of right weights and identical row contributions to the virtual one. Then L<=B-(p-1) and the remaining pure-flexible columns suffice. This is legitimate disjoint split, not a relaxed column budget. Whole-board complement handles the other pure sign.

All sectors at p>=8 now closed in combination:
- no middle: [Euclid Catalan](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6);
- h>=p: [Shannon common-cut/low flexible proof](https://github.com/eliottcassidy2000/math/commit/c528e1c0af31051cc8eb8d7bd582c434a40b9eb6) and [high-interior proof](https://github.com/eliottcassidy2000/math/commit/fbc69c6221bff3944eeb96cc67ec6fe94b555605);
- 1<=h<p with both flex signs >=2: [one-middle](https://github.com/eliottcassidy2000/math/commit/ceb4e0233f09e3e29bf6864fc358a1e34b1d4c52) and [rich-sign](https://github.com/eliottcassidy2000/math/commit/139aeae048f6c318fe686a4d13e054558b6113a4);
- pure sign and minority-one: [previous](https://github.com/eliottcassidy2000/math/commit/daa860839e8a6cc9b6655276cd26681fdcb771a4) and this closure.
- lower B witness in Euclid's all-zero proof.
For p3 counterexample before and [B+floor(p/2) universal upper](https://github.com/eliottcassidy2000/math/commit/008a731f3de951cd14739caaa8c16de09609635e) give optimum4, not B=3.

This exact short-side matrix-lift result is not a proof of Chan-Pak or an identified Erdős conjecture. The main structural point is that a two-unit potential gain crosses the fixed/flexible seam; the final two small columns combine into the one larger transfer that needs only one extra gain.
