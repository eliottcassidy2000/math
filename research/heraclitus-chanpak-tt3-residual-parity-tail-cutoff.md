# TT3 changed-contact return: parity closes the residual 011 cone

2026-12-23. Follows [Fermat S5988](https://github.com/eliottcassidy2000/each-problem/commit/4a9bfd2b8e59980c74b84008beae8d391f823b78) and the [original changed-contact calculation](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/chanpak_changed_contacts_20261117/README.md). The proposed unbounded t=2 residual suffix is impossible; indeed every effective t=2 suffix has length at most TWO. This does not exclude changing nontransitive cores.

## 1. The overlooked universal parity

For ANY physical D,q the source with a nonempty transitive slot B=TT_k has Hamilton count
    H(T)=L+J+W(2^k−1).
Both H(T) and J=H(D−q) are odd by Rédei, therefore
    W ≡ L (mod 2),    3L−W+J ≡ 1 (mod 2).
This uses the actual source tournament, not a conjecture about arbitrary integer state coordinates. In particular S5988's residual 011 equation 3L−W+J=28 is impossible on every physical state. Equivalently, with a final run of b ones, the required 2^b(W+J)=6G−56, G=L+e odd, yields 2^(b−1)(W+J)=3G−28 odd; b>=2 is impossible. The alternating block 01 changes the F-register by 2J, which never changes the obstructing parity. An exponential compensating length cannot rectify this one bit.

## 2. Sharp structural reduction: only lengths 0,1,2 remain

The transfers are 0:(L,W,e)→(L+W,2W,J), 1:(L,W,e)→(L+e,2W+J,0). The exact t=2 return asks −6L+e+J+W=−56. The source already excludes transitive D−q (J=1), and 7 is a forbidden Hamilton count. Thus J>=3 odd, J≠7; G>=J, W>=J if positive, and W=0 is the sink state L=0,G=e=J.

A terminal 0 demands 2W+3L=J+28 before it, hence L and W odd. If there is a preceding symbol it cannot be 0, which makes W even. For a final 10 the exact earlier condition is 4W+3G+J=28. If W>0, this implies 8J<=28, so J=3. Solving 4W+3G=25 with G odd>=3, W>=3 gives W=4,G=3 as the only possibility. This is ruled out below. If W=0, G=J and the equation reduces to J=7, impossible. Thus no length>=2 effective tail can end in 0.

The only final run of ones has length1. If preceded by 0, the exact earlier condition for suffix 01 is W+3L+2J=28. Suppose there is also one earlier appended symbol. If it is 0, the condition before that symbol reads 5W+3L+2J=28, so for W>0 we get 7J<=28, J=3. Solving 5W+3L=22 gives W=4,L=2 and odd G between J and L+J, hence G=3 or5. If the earlier symbol is 1, the condition reads 2W+3G+3J=28; positivity forces J=3, and 2W+3G=19 gives W=5,G=3. These low states are all impossible.

For a prefix with W=0 ignore arbitrary leading zeros. Its first effective symbol is 1 producing W=L=J. In the 01-branch the value W+3L+2J after zero, one or two effective initial symbols is respectively 2J,6J, or 10J/8J. None equals 28 for odd J>=3. After three effective initial symbols its values are 18J,16J,20J,12J for 100,101,110,111 respectively; all >28. This register never decreases on append. A single final 1 from sink would require −4J=−56, impossible; a pure zero tail from sink is unchanged and has positive deficit. This closes all effective sink-origin tails on t=2.

### The small-state exclusions (classical strong minimum)

By [pinned Busch provenance](https://github.com/eliottcassidy2000/math/blob/e2c59b2c2f09800d1d6be99cbf3798d94a8a20a4/session203/induced25-51-rebuilding/dependencies/THM-4744_BUSCH_PROVENANCE.md), strong order≥5 has H>=9, and the strong 3,4 cases have H=3,5 respectively. Hamilton counts multiply over ordinal SCC factors. If G=J=3, D consists of one C3 component and singleton padding, and q cannot belong to the C3 (deleting it would give J=1). As a singleton SCC q has e=0 unless it is a sink, in which case e=G. Thus L is 3 or0, not2. Also W is divisible by3: write D=A→q→B and use W=H(A)(P₂(B)−H(B)). If the C3 is in A then H(A)=3; if in B then H(B)=3 and P₂(B)=12·2^m by ordinal multiplication. Thus W=4 or5 impossible with G=J=3.

If G=5,J=3, D has one strong order-four component and singleton padding, with q inside that component. When there are trailing singleton SCCs, e=0 and L=5. Otherwise its endpoint count equals that of the strong-four marked core, unaffected by preceding singleton SCCs. The two marks in the strong-four tournament whose deletion leaves C3 have e=1,2 (direct four-vertex enumeration; equivalently enumerate its 24 labeled orientations). Thus L=4 or3, not2. This eliminates the last low state.

Consequently from a positive starting W the only nonempty possible t=2 effective suffixes are 0,1,01, and none longer than two. These are necessary formats, not claims of attainment. The residual zero-prefix changing D is still open; a t=2 return can already occur before appending anything only if the genuine core satisfies its deficit equation. t=4 bounds in the peer proof remain intact.

## 3. Controls and historical splices

Every labeled tournament on 2..5 vertices and every mark was checked by exact start/end subset DP: 5,404 marked boards, 46 distinct state packets, universal parity in every one. All 94,162 physical state/append-word checks through length10 from these packets have no t=2 return. This finite negative control is not a general nonexistence claim.

- [November literal Pollock parity cube](https://github.com/eliottcassidy2000/math/commit/4de89c2193dbd1de3ea66b37d28ae2764a2c2916) retains an exact third-order sign despite matching lower moments. Here a single universal parity survives even arbitrary alternating suffixes.
- [Session188 endpoint parity transfer](https://github.com/eliottcassidy2000/math/commit/50531486990ed409a1552dceb51a0004e63c3c98) transports a named endpoint XOR through arbitrary child path-cover profiles; our W≡L gate comes instead from the odd source total, and is valid even when the child is not a singleton.
- [THM4744 complete low-count inventory and Busch provenance](https://github.com/eliottcassidy2000/math/blob/e2c59b2c2f09800d1d6be99cbf3798d94a8a20a4/session203/induced25-51-rebuilding/dependencies/THM-4744_BUSCH_PROVENANCE.md) supplies the exact small SCC classification needed only after the parity cutoff.
- Fermat S5988 isolates the signed residual; this proof uses its literal maps and absolute equation, and closes its remaining effective-tail issue without an assumption of periodicity. No universal Chan–Pak claim.
