# The first saturated prime anchor is exactly 251 for the fixed shared-support observer

Fix the 16-row, 15-paired-sweep preprocessing and forward upper-bound gate of the [251 one-anchor certificate](https://github.com/eliottcassidy2000/math/blob/6fd6b49464dc80ba72601a9ae1bd55925432374d/research/gilbreath-single-anchor-251-exact-shared-support-certificate.md). The first **152** source gaps already equal their derived lower endpoints. In this initial saturated range a single prefix anchor fixes the entire prefix up to its position. The earliest anchor that certifies the wall in this fixed forward observer is boundary **52**, prime **251**. Every anchor at boundaries **52 through 152** (ending at prime **887**) works.

For the proof, q_i=(actual source−derived lower endpoint)/8 is a nonnegative integer on the measured tape. The replay checks q_i=0 for i<152 and q_152>0, so every anchor at j≤152 has zero residual and fixes exactly the named prefix of the upper-bound input (already pinned positions may be redundant). Increasing j within that range can only lower its starting cap vector. Every forward gate is monotone in the upper caps: all direct and metric terms are monotone, and the exact diamond maximum is over a set that shrinks when a cap drops. Taking minima and clipping to the independent upper endpoints preserve monotonicity. The one-anchor run at boundary 51 (prime 241) has its first uncertified wall at depth **196**; monotonicity therefore excludes every earlier anchor, including no additional anchor at all. Boundary 52 certifies reset at 345, so all later saturated boundaries work, by monotonicity and the continued presence of the true data. The witness at boundary 152 also resets at 345 in this observer.

To replay, replace the final trial in the linked certificate by:
~~~js
if(q.slice(0,152).some(Boolean)||!q[152]||p[52]!==241||p[53]!==251||p[153]!==887)
 throw Error("saturated prefix");
if(trial([51],[]).fail!==196||trial([52],[]).reset!==345||trial([152],[]).reset!==345)
 throw Error("threshold");
~~~

The optimality is within this fixed observer and only for the first anchor address; it does not rule out an earlier anchor in another model or prove an infinite wall statement.