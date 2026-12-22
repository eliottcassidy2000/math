# Actual five-unit-background third-shared-bit leakage grows without bound
2026-12-22, Shannon. Extends the unconditional 1/2-bit numerical veto and Riemann's coarse-center compatibility question. This is an actual integer absolute-difference board, not a nonrealizable relaxed center assignment.

## Exact counterexample with a new positive structural ingredient
Use a marked raw spike X at index 0. The only other nonzero raw sites are −1, +5,+6,+7,+8, each equal to ONE. All remaining background zero. Thus B=1. For any j≥0 take marked cone arms a=4,b=8j+4, with X sufficiently large (X=2(a+b) suffices). Then
h(4,8j+4)=4+2 floor(j/2).
The shared binary bit is exactly the third (a&b=4), yet its height is unbounded. Thus no uniform C·B third-shared-bit veto is possible, even for five unit background spikes. This also produces high cells away from the marked large source's linear mask; the finite small-side structure, rather than magnitude mismatch, causes the leakage.

Direct actual raw integer replay for j=0,...,100 agrees (with X=2(a+b)). Independently Riemann found a periodic raw background; this version improves it to just five unit entries independent of depth.

The proof gives a useful new mechanism: the leakage is carried by a **16-step one-dimensional drift register**, with all three smaller-arm coordinates returning exactly to their old states. It does not require a growing number of nonzero raw background sites; hence a theorem charging only raw support count, number of large spikes, or B cannot suppress it. The actual nonzero pattern is a very sparse periodic cooling receipt, not a typical independent-geometric background.

### Axis receipts and exact normalization
For a=0 or b=0, the affine active deficit equals cumulative side-only apices, since the marked X is larger than all inputs. Left receipts s_a are 1 for all a (only the adjacent one). Right receipts t_b = 1[b≡5 mod8]. Why? The right raw bits at positions 5,6,7,8 are binomially transformed along their boundary by Rule90: mod2 transform is involutive. Inverse transform of t_{j}=1[j−1≡4 mod8] is Σ_{k⊆(j−1)}1[k≡4 mod8] mod2. By Lucas this is 1 iff j−1<8 and bit2 set, exactly positions 5..8. Since differences of binary values equal XOR exactly, this inverse is valid for ACTUAL side-only apices.

Write T(b)=Σ_{j≤b}t_j. Formally a marked cell at active a&b=0 has height X−D(a,b) with D≥0; inactive cell has height h(a,b) independent of X. Normalize F_a(b)=D(a,b)−T(b) at active cells, F_a(b)=h(a,b) at inactive cells. Axis data F_0(b)=0 and F_a(0)=a for 1≤a≤4. Let u=F_{a−1}(b), v=F_a(b−1); p,q respectively denote activity of above and left parent. The exact formal recurrence is:
p=1,q=0: F=u+v;
p=0,q=1: F=u+v−t_b;
p=q=1: F=|u−v+t_b|;
p=q=0: F=|u−v|.
This is just the absolute-difference recursion after separating the common spike and the known cumulative right cooling. It retains the actual signed correlation between coarse centers and axes; no arbitrary coarse choices.

### Sixteen-step drift
At b=16s write state (F1,F2,F3,F4)=(1,2,3,A), A=4+2s. For offsets 1..16 the exact state table is:
1 (1,3,0,A)
2 (1,2,2,A+2)
3 (1,1,1,A+3)
4 (1,2,3,A)
5 (0,1,1,A−1)
6 (0,1,0,A−1)
7 (0,1,1,A−2)
8 (0,1,2,A)
9 (0,1,1,A+1)
10 (0,1,0,A+1)
11 (0,1,1,A+2)
12 (0,1,2,A)
13 (1,1,0,A)
14 (1,0,0,A)
15 (1,1,1,A−1)
16 (1,2,3,A+2).
Each step follows the displayed recurrence with t=1 at offsets 5,13 and zero elsewhere, and all absolute-value choices hold for A≥4. Thus exact induction returns the lower three rows and adds two to the fourth. Offset 4 and 12 are inactive at a=4, giving the theorem. The normalized entries are bounded by b/8+7, T(b)≤b/8+1, so all active deficits up to the target ≤b/4+8. More directly the finite first block and the drift table verify X=2(4+b) is above every active deficit for b≥4. Hence the formal affine evaluation is an actual integer board by induction, not an asymptotic conjecture.

### What it changes in the numerical program
The low shared-bit veto cannot be extended to fixed 8-block high-path geometry just by replacing 2B with some universal constant B. On the other hand this exact chart localizes the obstruction to a repeated signed receipt cycle, and its actual raw support (five unit entries) is vastly atypical under independent geometric gaps. A viable probabilistic approach must price the distribution of repeated side cooling patterns jointly, or use a near-unity raw pattern/density obstruction, rather than a deterministic bound only in B or a count of substantial spikes. The normalized F recurrence is a finite-width driven transducer for arbitrary binary cooling words; it provides an exact starting point for finding which patterns create positive leakage and what their measure costs.

## Three fresh archive splices
- [October low-bit affine rewrite compiler monotone/terminal switches](https://github.com/eliottcassidy2000/math/commit/427adb74eebedb07f9aa9f8a8bb3b8d500c82662): a periodic register now gains actual height, rather than just sharing a residue.
- [March rational three-axis block codec](https://github.com/eliottcassidy2000/math/commit/86fbe7d7483f5fcc2433ace08250a43173c8d8c9): separate axis cumulative baseline from the local transfer state.
- [Dyadic sheet-response recurrence with marked clock carrier](https://github.com/eliottcassidy2000/math/commit/823d66eed468e8f8bdca200bb433284cf15a0d1b): use the named 16-step returning lower rows to isolate drift, not an averaged center sequence. 

The example demonstrates the missing numerical leakage can occur on an actual bounded background, not that such a sparse chart contributes to failure in the prime or Cramér setting.


## Statistical repair: negative drift on the exact width-four binary receipt transducer
The five-entry pump is very non-typical in the uniform independent binary-background affine model. At times b≡0 mod8, the first three normalized states take precisely ten reachable control values:
000,111,011,122,001,112,012,123,023,022.
The first eight are the cumulative sums of three initial binary receipts; closure over all 256 possible next receipt bytes adds the final two and no more. All intermediate first-three coordinates have absolute value at most 3. Since each byte input is arbitrary, this is a finite exact certificate, not an inferred eventual pattern.

Writing Z=F4(8j), at Z≥40 the next byte maps Z→Z+Δ with each Δ in [−8,2], independent of Z. The sign in each of the eight row-four updates is fixed in the high regime: each step changes the value by at most 4 and the starting buffer 40 prevents crossing zero. Direct evaluation over the ten controls and 256 words gives the following conditional drift sums (divide by 256):
000 −560; 111 −512; 011 −512; 122 −560; 001 −464; 112 −512; 012 −512; 123 −464; 023 −560; 022 −464.
The worst conditional mean is −29/16. Thus, under iid fair binary raw right background, the triangular self-inverse Pascal transform makes the receipt bits themselves iid fair, independently of arbitrary fixed left receipts. Uniform Hoeffding gives, for θ=1/8,
E exp(θΔ) ≤ exp(−(29/16)θ + (10²/8)θ²)=exp(−1/32)<1.
For Z<40, Z≥0 at every b≡0 mod8 because the last update has one active above parent (F3≥0) and one inactive left parent, so next Z≤72 by the same bounded-step estimate. Iteration yields
sup_j E exp(Z_j/8) ≤ exp(4/8)+exp(72/8)/(1−exp(−1/32)).
At a third-shared-bit phase b≡4 mod8, the normalized state F4 is the actual inactive height and differs from the previous phase-zero register by at most 16. Hence the formal affine leakage has an exponentially decaying tail UNIFORMLY in b, and the maximum over b≤N is O(log N) with high probability. This does not assume independence of the derived cells, only the exact triangular side-receipt map in the binary model.

Reproducible finite verification:
step(old,b,t):
  x=0; new=[]
  for a=1,...,A:
    p=((a−1)&b)==0; q=(a&(b−1))==0
    y=old[a−1]
    v= p!=q ? (p ? x+y : x+y−t) : abs(x−y+(p?t:0))
    append v; x=v
  return new
Enumerate A=3 controls starting from cumulative binary s1,s2,s3, close under eight updates for all bytes; A=4 start fourth coordinate 40, repeat, record final minus40. The 10-state closure, 2,560 exact increments and their drift sums give the table above; as intermediate first-three values≤3, the high-regime sign verification follows uniformly for Z≥40, not merely a single tested value.

This is a probabilistic repair of the third-bit failure in the *binary affine chart*: rare coherent periodic cooling can pump linearly, but generic fair binary side receipts force negative drift. It does NOT yet extend to unbounded independent geometric backgrounds or finite-H reflection after affine onset fails. Their side-only residues are triangular but their heights are not bits. The controller's actual height states must be priced rather than substituted by parity.
