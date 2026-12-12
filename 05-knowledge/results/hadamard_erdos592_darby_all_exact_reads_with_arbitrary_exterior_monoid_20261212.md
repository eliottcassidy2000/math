# Joint exact lengths and interiors still fail with noninvertible exterior products

2026-12-12. On Darby's actual Γ₁ graph, a finite palette may read all six exact exterior lengths, every exact numeric interior label and mark, and every exterior run's value in an arbitrary fixed finite monoid on the three marks. It still has a monochromatic triangle. This also works if the transitions have ultimately periodic dependence on the numeric label. It does not require a group ideal. The palette itself is arbitrary on this combined data.

## Keep the inverse seam and the active countdown controls

Choose a large universal eventual exponent D for the monoid, also divisible by any eventual periods of the optional numeric decoration. All labels are chosen above its finite exceptional range and in the multiples of D. The fixed normalized letter values are U,T,B. Let F=U^D and W=(TF)^D B; all complete blocks used in the proof have value W. Write e=W^D, g=W^(2D−1). Their realization uses D and 2D−1 complete blocks, respectively, so the total planned count of full blocks for each vertex is 0 mod D after counting one for each active block. Top selectors are thus free to be taken arbitrarily large in the multiples of D; any remaining blocks are absorbed as final repeated e programs.

Use the same physical split box as in the earlier finite-numeric-alphabet proof:
```
A: B g P, Q e
B: B e, g P, Q e, e
C: B e, g P', Q e, e, g P', Q e, e.
```
Here P is A/B's prep ending in the first ordinary countdown; P' also includes the ordinary–triangle–ordinary continuation; Q is the rest of the active block. The formal values are P=TF, P'=TFTF, Q=F(TF)^(s−2)B with s a large multiple of D. Thus P'Q=W. For C, use P' as the opening piece of a block split inside its second ordinary countdown. As before e is idempotent and eg=ge=g, gWe=e, PF=P, FQ=Q; this gives literal common six exterior products on the three projected edges, independent of the following length choices.

## Residues of the raw counts

In addition to its monoid value, a complete block of this form has length 1 mod D (its s triangles and ordinary stretches are multiples of D in total, then it has one box). Thus e contributes 0 and g contributes −1 to length mod D. The partial lengths P,P',Q have residues 1,2,−1 respectively. Including the top box at the start, the two outside lengths a,b of the first endpoint have residues 1,−1, and the four outside lengths of the second endpoint have residues (1,1,−1,0). For a type (s,t) with s,t multiples of D, use the same invertible coordinates as the six-length proof:
```
X=a+t+1, Y1=D1, Y2=D2−s, Y3=D3, Y4=N, V=a+b+2t+1 .
```
Here D1,D2,D3,N are cumulative counts of the second endpoint. The residues of (X,Y1,Y2,Y3,Y4,V) are (2,1,2,1,1,1), and those of the exact interior labels are 0. Crucially the shared coordinates match in residue as well as value: X(BC)=Y2(AB), V(BC)=Y4(AB), X(AB)=X(AC), Y4(AC)=Y4(BC), V(AB)=V(AC).

## Independent tuning preserves those residues and products

For A's X and AB's Y2 choose the first preparation countdown selector to hit the desired affine target. Its variable part has coefficient one, and changing it by D keeps the monoid product; the exact future itinerary contributes its fixed number of positions. For C2 and C5, which end at the partial prefix P', vary the length of the ordinary prefix of the second countdown by multiples of D. This achieves the target for that cut without affecting its product. Choose the second countdown selector above the needed prefix length and the clock, in the multiples of D, so its remaining slack is positive and again a multiple of D. Its later closure Q is not assigned a target until the next batch. All other count choices (including C3/C6, whose initial closure was just forced) spend the final countdown of a complete spare block in that batch, after any required closure and any surplus blocks. This final selector tunes the count affinely in the desired residue after all earlier terms are known, and the complete block retains value W. Each tuning variable can therefore realize every sufficiently large target in its residue. Exact interior numeric labels are still individually free arbitrarily high in the multiples of D, including the selector after the interior triangle because the prescribed right length is a multiple of D.

## One joint Ramsey tuple

Subtract each slot's residue representative from its value (0, 1, or 2), so every normalized value is from the multiples of D. Use the order of choice
```
X, Y1, [first exact interior run], Y2, [middle exact interior run],
Y3, [last exact interior run], Y4, V
```
for each edge. The global interleaving is the same as in the joint exact-length proof, and shared entries have the same normalization. Choose each new normalized value in a common infinite homogeneous set above all earlier selected values and above the actual feasibility bound; forced physical labels just raise finite later bounds. For each type, finite-arity Ramsey stabilizes the whole observation on that set, including the exact interior labels, all six lengths, and the common monoid products. The finite shift-graph obstruction then forces a monochromatic triangle.

The numerical residue offsets are what allow the exact-read and local-group arguments to coexist. This does not allow arbitrary exterior numeric register comparisons combined with exact lengths: the count-tuning selectors may not belong to an arbitrary sparse Ramsey reservoir of exterior labels. Nor does it settle unrestricted #592.

Inputs: https://github.com/eliottcassidy2000/math/commit/603f6123eacdbadcb27b01c80d95347dba678d24 and https://github.com/eliottcassidy2000/math/commit/e97fa37f342d38ed7e1ab247b8c5876896cda830 .
