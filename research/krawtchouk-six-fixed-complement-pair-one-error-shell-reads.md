# Six fixed nonconsecutive reads correct one bad signed shell report

The [eight-read result for consecutive prefixes](https://github.com/eliottcassidy2000/math/blob/89665737b7bfb60833a5fea1b8184394aed3510d/research/krawtchouk-prefix-eight-sharp-single-report-correction.md) allows an unknown shared nonzero signed amplitude. In the same model, let m≥10 be a triangular cube dimension, use address u=m−2j, and allow arbitrary distinct weights. **Six is sharp** in every triangular dimension m≥10. The smaller positive triangular dimensions 1,3,6 cannot correct one error with distinct reads.

Use the six weights {0,1,e,o,m−1,m}, where:
- If neither m nor 3m−2 is square, take (e,o)=(2,3).
- If m is nonsquare and 3m−2 is square, take (e,o)=(2,7). In particular the 66-tile cube takes {0,1,2,7,65,66}.
- If m is square and 3m−2 is nonsquare, take (e,o)=(4,3).
- If both are square, take (e,o)=(4,7). Such m must be odd, since even squares give 3m−2≡2 or 6 mod 8.

For m=1 or 3, fewer than three odd reads are available. For m=6, u=±4 is a cubic-zero reflected pair; with equal amplitudes it differs only at weights 1 and 5 even in the full bank, so correction is impossible.

## Why the complementary reads help

Normalize each report by its known nonzero degree scaling, so low weights report aP_r(u) with P_r=r!K_r. By complementation, the properly rescaled reports at m and m−1 are εa and εau, where ε=(−1)^j. A noncentral reflected pair u,−u with amplitudes a,a differs only at odd degrees; the same reflected pair with amplitudes a,−a differs only at even degrees. Therefore a one-error bank needs at least three weights of each parity, giving the lower bound six.

For the six-read banks, different amplitudes at the same address differ on at least three reports: at u≠0 the four complementary coordinates work, and at u=0 the two weight-zero partners and the even interior weight work. Now compare different addresses. With opposite ε, the two constant partners differ at least once and the two linear partners at least once. They can give just two differences only if the amplitudes are equal or opposite and v=−u≠0. Equal amplitudes are separated by the odd interior read, opposite amplitudes by the even read, since those weights do not vanish at the relevant noncentral addresses. Here use the [all-height degree-seven classification](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md) and [quartic classification](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md); the latter has its only triangular holes at 66, not a square.

With equal ε, either both partner groups disagree (four differences), or exactly one group disagrees. We need one of the two interior reads to disagree in the latter case.
- For e=2 and equal amplitudes, equal P₂ forces reflection, so the odd interior read separates. If the linear group agrees but amplitudes differ, both addresses are nonzero and equality at P₂ forces uv=−m. For o=3, equality at P₃ as well would imply u²=v², hence m square, excluded.
- For e=2, o=7 in the cubic-hole case, substitute uv=−m into equality of P₇(u)/u and P₇(v)/v. Since m is nonsquare, u²≠v². Writing H=u²+v², division by u²−v² gives H²−(21m−70)H+104m²−630m+784=0, with roots 13m−56 and 8m−14. Neither is possible mod 16 with m triangular, 3m−2 square, addresses of parity m, and uv=−m. The finite check below uses a full residue period.
- For e=4, o=3, suppose the linear group agrees. Equality of cubic/linear ratios forces reflection, and at a square address u²=m the quartic is −2m(m−1); more generally the quartic has no holes at square triangular dimensions by the classification above. Therefore opposite amplitudes cannot match there. If the amplitudes agree and both interior weights match, a nonreflected pair must satisfy u²+uv+v²=3m−2 and u²+v²=6m−8. These imply (u−v)²=4(3m−5), impossible when m is square: 3m−5≡2 or 3 mod 4. The reflected case is separated by the nonzero cubic since 3m−2 is nonsquare.

- For e=4, o=7 and both square conditions, m≡1 mod 8. With equal amplitudes, equality at the quartic forces reflection or H=u²+v²=6m−8; the latter is impossible mod 8 as H≡2 and 6m−8≡6. Reflection is separated by the seventh weight. If the linear reports agree but amplitudes differ, reflection is separated by the nonzero quartic. Otherwise H=u²+v² and V=uv obey, from equality at the two ratios P₄/u and P₇/u,
```
V(H+V−6m+8)=3m(m−2),
H²−V²−(21m−70)H+105m²−630m+784=0.
```
There is no solution modulo 16 for odd square m and odd u,v, as the following 128 cases show:
```js
for (const m of [1,9]) for(let u=1;u<16;u+=2)for(let v=1;v<16;v+=2){
 const H=u*u+v*v,V=u*v;
 if((V*(H+V-6*m+8)-3*m*(m-2))%16===0 &&
    (H*H-V*V-(21*m-70)*H+105*m*m-630*m+784)%16===0)
  throw Error([m,u,v]);
}
```

The minimum distance is therefore ≥3, and the usual candidate-amplitude enumeration corrects one arbitrary report.

```js
const mod=x=>((x%16)+16)%16,Q=new Set([0,1,4,9]);
for(let n=0;n<32;n++){
 const m=mod(n*(n-1)/2); if(!Q.has(mod(3*m-2)))continue;
 for(let u=m%2;u<16;u+=2)for(let v=m%2;v<16;v+=2){
  if(mod(u*v+m)!==0)continue;
  if(mod(u*u+v*v-13*m+56)===0||mod(u*u+v*v-8*m+14)===0)throw Error("local witness");
 }
}
```

The archive motifs are calibrated [common-witness reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [rotation and support census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-cyclic-lucas-exact-bank-census-and-resolution.md), and the [cyclic completion gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-long-cyclic-interval-pure-erasure-threshold.md) between a prespecified and a chosen bank. This is exact signed scalar recovery for the marked cube, not prime-window reconstruction.

## Feedback saves exactly one read: five adaptive reads are sharp

Start with the four complementary reads, normalized to (a,εa,au,εau). If the transcript is a valid noiseless state, that state is unique even against one error: any two states differ in at least two of these four coordinates. If invalid, enumerate states within one mismatch. There are at most two:
- If a received pair has unequal magnitudes, it contains the error. The other pair is clean. A clean constant pair fixes a and ε and leaves at most two proposals for au. A clean nonzero linear pair fixes au and ε and leaves at most two proposals for a. A clean zero linear pair requires the central address, fixing ε; the faulty constant pair leaves at most two amplitude proposals.
- Otherwise both pairs have equal magnitudes internally. A zero constant pair is impossible under one error; a zero linear pair fixes the central address and again leaves at most two amplitude proposals. If both pairs are nonzero, disagreeing internal signs are the only interesting case. Write the received pairs as (A,ε₀A) and (B,−ε₀B). A candidate has address ±B/A. For shell parity ε₀, a=A and each address gives at most one state. For shell parity −ε₀, au=B and each address gives at most one state. Each address has exactly one shell parity, so there are at most two states total.

If two candidates remain, both have already used their one error. At least one of the two remaining interior weights from the applicable six-read bank separates them, since the full bank has distance at least three. Read that weight as the fifth query.

For the lower bound restrict to the two endpoint addresses ±m and amplitudes ±1. After known nonzero rescaling, an even read reveals one binary bit and an odd read reveals a second independent binary bit: reflection flips the sign of odd degrees, while amplitude flips both. On a noiseless path of any four-read strategy each bit must be read at least twice, or the opposite state of an insufficiently read bit can fake the full transcript with one error. Thus both bits are read exactly twice. Change the response at the final read to the opposite bit. The same transcript now arises from two states: one lies only at the final query, and the other flips the corresponding bit and lies only at its first query. The query path is identical because the received transcripts are identical. This rules out four adaptive reads even if repeats were allowed. At dimensions 1, 3 and 6 the full distinct bank already has an ambiguous one-error transcript, so feedback without repeats cannot help.
