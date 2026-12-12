# Darby exterior automata can read arbitrary finite numerical decorations and still fail

2026-12-12. The fixed finite monoid obstruction extends beyond the three marks. First apply any fixed finite coloring to the numeric labels, then let arbitrary finite automata read the decorated exterior runs. Exact interior labels may still be retained. No finite palette of this information avoids a monochromatic triangle on Darby's actual Γ₁.

The same assertion permits any finite list of finite-color tests of fixed arities on increasing tuples of numeric labels, if the exterior readers use the test values as finite decorations. Indeed after Ramsey thinning all test values are constant separately for each arity and test. In particular this covers a fixed finite numerical window with arbitrary finite-valued tests (not just residue tests). Tests supplied to the reader with variable tuple size or producing unbounded output are not asserted.

## Put every numeric label in the same homogeneous set

Choose D large enough so for every element x of the finite transition monoid M (combine multiple readers by product) every positive multiple of D has the same power x^D, and x^D is idempotent. Choose an infinite H inside the positive multiples of D on which each specified finite-color numerical decoration is constant, by pigeonhole or fixed-arity Ramsey. All numeric labels used below, *including every selector*, will be in H. Thus the decorated mark transitions specialize to fixed elements U,T,B. Write F=U^D.

This creates a possible counting obstruction: the top selector may now only be a multiple of D. An arbitrary local-group program may have the wrong length modulo D. The following explicit cyclic local-group program reserves that arithmetic degree of freedom instead of assuming it away.

Restrict every complete spare block to selectors in H, successively above the running clock. It has value
```
W = (TF)^D B
```
regardless of the actual labels: the number of segments is a positive multiple of D and each chosen ordinary countdown length a positive multiple of D. In the seven-C proof let p,q,k and p−q all be large positive multiples of D. A or B starts its active itinerary at a preparation of value P=TF, since the first countdown selector h in H and its prescribed left length are both divisible by D. The exterior prefix on AB after the B itinerary u^p t u^p has value P'=TFTF. A or B's closing fragment Q is F(TF)^(s−2)B for its active block's selector s in H. This value is independent of s once s is sufficiently large, by eventual periodicity. The full rejoined block P'Q has value W, since FF=F. C realizes the same P',Q by pausing just inside its second ordinary countdown; spot lengths can be chosen as positive multiples of D, independently of the numeric labels used for ordinary positions. The exact right-countdown selector in an interior also lies in H: its required ordinary length is a multiple of D, and remaining slack stays positive by going high enough.

Use e=W^D and g=W^(2D−1), represented respectively by D and 2D−1 complete spare blocks. Then e is idempotent, eg=ge=g, and gWe=e; all statements follow from exponents modulo D in the stable range. Keep the previous physical batch list:
```
A: B g P, Q e
B: B e, g P, Q e, e
C: B e, g P', Q e, e, g P', Q e, e.
```
Interior itinerary pieces are still placed at the seven-C schedule's interruptions. All six exterior values agree across AB, AC and BC exactly as before; in particular the first and last four-fold C merges remove gWe, and the added A flanks multiply P or Q by F on the stable side. Every completed active block contributes **one** to the number of blocks opened by the top selector. Consequently each total planned block count is zero modulo D: the e programs are zero, each g program contributes −1, and each active block contributes +1. Choose the actual top selector in H larger than planned; the difference is a multiple of D and is absorbed by repeating e programs in the final batch. This is why the numerical thinning is compatible with all the top-level clocks at once.

Finally thin H further by fixed-arity Ramsey for the palette on the exact numeric interior labels, separately for the finitely many interior types of a shift graph too chromatic for the palette. The exterior products remain fixed. All finite selector choices can still be made in the thinned H, because each numerical condition now consists of a lower bound and membership in H itself. The shift-graph argument therefore produces a monochromatic triangle as before.

This shows why adding a finite number of digits or finite-color comparisons of bounded arity to the exterior alphabet cannot be the missing invariant. Exact exterior lengths, arbitrary numerical functions of the entire run, and the unrestricted #592 edge-splitting question remain outside the result.

Prior physical seam construction: https://github.com/eliottcassidy2000/math/commit/efd3bacab42db9482d77aa47887071f837f54b7c

## Register readers with exact coordinate memory

A stronger reader can keep a fixed number of registers containing actual previously read labels, copy registers, and compare the current label and the stored ones by any fixed finite family of finite-valued tests. The tests may query nonadjacent labels and can distinguish equal register contents. This still cannot split Γ₁. To see this, include in the Ramsey thinning every test with every equality/order pattern of its inputs (and any fixed constants), expressed as a coloring of strictly increasing tuples of distinct labels, up to the bounded arity. Hence a test result on the chosen reservoir depends only on the relative order and equality pattern of the labels supplied. Store the total preorder of the nonempty registers, not their values: the next input is larger than all previously read labels; copying, resetting, and dropping preserve a finite set of preorder states. This yields a genuine finite-state simulation on the thinned reservoir. It can run across all nine runs in chronological order; run boundaries and endpoint identities can be read as fixed markers, and for each run store its transformation on the finite state set. The interior labels are still available to the final palette verbatim, separately from this simulation.

For absence of circularity the number of abstract states and the number of possible transition functions are bounded in advance by the number of registers, control states, and allowed markers, independently of the constant test values chosen by Ramsey. Choose D universal for the full transformation monoid on that bounded state space, before thinning. This model does not allow creating new register values by unbounded numerical arithmetic, keeping an unbounded counter, or an unbounded stack.
