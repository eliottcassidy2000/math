# Two or three lies do not incur the fresh-covector surcharge in the mod-25 hinge

Use the actual known-separation hinge in the [26-covector observer](https://github.com/eliottcassidy2000/math/blob/1d6e758a962c76124b2ade385f328c4571c08d5f/research/project11_hinge_fresh_adaptive_one_lie_exact_and_fixed_frontier_20261215.md). The four noncentral transverse equations are ℓ_j=offset_j. Their lifts ℓ_j+λv, λ∈F5, are five distinct named covectors per phase; here v is the common normal, centered at zero. The actual common scalar is not supplied.

With **two lies** and s=0,1,2 erasures, exactly **9+s** fresh adaptive reads suffice. With **three lies** and no erasure, exactly **11** suffice. These match the [unrestricted repeat-allowed lower bound](https://github.com/eliottcassidy2000/math/blob/a166a85e6313ddb08b0be01e3f8be810d7ebf3e3/research/project11_hinge_adaptive_faults_and_universal_phase_budget.md). Thus the fresh penalty at one lie does not persist monotonically to more lies.

## Two lies

Visit the four noncentral phases in order. At each phase use successive unused lifts, aiming for two reference replies there. If five attempts run out with only one reference reply, retain the one. Stop and reject as soon as three discrepancies occur; erasures are not discrepancies. Accept as soon as the reference counts are a permutation of (2,2,2,1).

On a reference input with at most two lies and two erasures, there are at most four total nonadvances. No phase can run out with zero reference replies, and two phases cannot both run out with just one (each would have used four nonadvances). Thus seven reference replies with the indicated loads suffice. On any branch that has not yet accepted, at most six reference replies have been collected, because phases are queried sequentially. Rejecting or accepting therefore needs at most 7+2+s reads. For a coherent comparison, on the branch v=0 any three distinct noncentral equations are inconsistent, so it can match reference replies at at most two phases, totaling at most four. On v≠0 at most one distinct lift agrees per phase, again at most four. Seven agreements are incompatible with a coherent input and only two lies.

## Three lies

Collect two reference replies at each phase, using fresh lifts; reject on a fourth discrepancy. Three nonadvances cannot exhaust all five lifts at a phase before its second reference reply, so the rule uses at most 8+3=11 reads. Any coherent input matches at most four of those eight reference replies, whether v is zero or not. Again the proof uses neither a calibration read of v nor repeated covectors.

This is one-reference verification, not coherent-input recovery. It does not give the optimum with four or more lies, or supply a source-level terminal elimination rule.
