# Two side corridors balance the two separate Mondrian pockets

[Euler's left corridor](https://github.com/eliottcassidy2000/math/blob/6d6ed92871d10f0947f586a4abd6b75d7c5dc39b/research/mondrian-loaded-clause-minimal-side-corridor.md) connects the lower pocket of the [2,945-tile loaded clause](https://github.com/eliottcassidy2000/math/blob/356141dc469cb4ff4864d54efd367509708417b9/research/mondrian-loaded-clause-integral-box-area-and-component-obstruction.md) to the upper **left** sliver. It leaves a separate right pocket. For a natural fixed order, this residual pocket still has half-integer area. The same total extra width \(3/4\), split into \(3/8\) on each side, clears both component area obstructions with no extra tile and with the same square-making stretch.

## The two regions

In native height 76 and width \(313/4\), order the lower adder arms by descending lower endpoint, after the leftmost edge coming from the clause node. Order the outgoing arms above \(u=37\) by descending upper endpoint from left to right. For each generic horizontal line the occupied section is one interval: a suffix below 27, the complete native width between 27 and 43, and an interval starting at \(1/12\) for heights above 43, with a nonincreasing right endpoint. The longest top arm reaches height 76, and the lowest arms touch the bottom. Ergo with side padding, the free interior is divided into one left and one right stair region, each joined along its own corridor. One cannot connect the two through the old top or bottom boundary. Rectangle interiors cannot span the two regions across the occupied strip.

The upper outgoing arms of \(u\) have aggregate area \(3\cdot333+396+75+2=1472\). Their common horizontal band has width \(313/4-1/12=469/6\), and its height above \(u\) is \(76-37=39\). This gives right-pocket area
\[
       \frac{469}{6}\,39-1472=\frac{3153}{2}.
\]
This area is wholly on the right even though the pocket starts above 43: the adder arms fill that entire band until their first top endpoint. With 3,002 missing tile units overall, the left pocket therefore has area \(2851/2\). It comprises the previously separated lower compartment \(5691/4\), plus the upper-left sliver of area \(33/12\). A left-only corridor of width \(3/4\) adds 57 area exclusively on the left. Its optional bottom tile subtracts one, but the right area is still \(3153/2\). Thus the particular left-only construction meets the gross area test but still cannot close with unit-area fillers in this ordered placement.

## Exact correction at the same box width

Use left and right padding \(\ell,r>0\) with \(\ell+r=3/4\). The two areas are now
\[
 \frac{2851}{2}+76\ell,\qquad \frac{3153}{2}+76r .
\]
Both are integers exactly when \(76\ell\equiv1/2\pmod1\) (then \(76r\equiv1/2\pmod1\) automatically). Thus the least positive padding on a given side is \(1/152\), and a balanced choice is \(\ell=r=3/8\). At that choice the respective integer demands are **1454 and 1605**. Their sum is 3059. The box is still \(79\times76\), and the common square stretch \(76/79\) is unchanged, so Euler's no-congruence replay for its original 2,945-tile subbank still applies. Translation by the split margin does not affect any dimensions or the false-input rational veto.

This does not tile either staircase. It does replace an impossible filler target by two explicitly specified integral-area targets, with no further obstruction from their component areas.
