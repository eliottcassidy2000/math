# Prime 11 suffices with twelve-level Gilbreath cones

Run the same [prime-23 shared-support observer](https://github.com/eliottcassidy2000/math/blob/ca23ecb138ed4e0cdcf01763c153171adabe3ba2/research/gilbreath-prime-23-one-anchor-binary-reset.md), retaining its 16-row, 15-paired-sweep preprocessing, its cap 36 and supplied mod-8 colors through row 64. Increase the forward exact-cone depth from five to twelve. Then the earliest successful prime anchor in this observer is **11**, fixing the first three half-gaps 1,1,2 because their lower endpoints sum to (11−3)/2=4. A full binary reset is still certified at row 64; no individual gap was read.

At the preceding anchor 7 the wall already has an uncertified value at row 2. No increase of the *forward cone depth alone* can fix that particular failure with the same preprocessing and anchor, since a row-2 cone already sees the entire two-row ancestry regardless of depth beyond two. All earlier anchors pin only subsets of the same saturated prefix, hence fail by monotonicity. This is a restricted earliest-address theorem, not a lower bound for different preprocessing or for an observer enforcing further global constraints. An intermediate tradeoff also works: eight-level cones with prime 17 certify the same row-64 reset.

Replay: take the linked prime-23 code through the definition of initial, then replace its last checks by:
~~~js
if(p[3]!==7||p[4]!==11||p[6]!==17||String([...base.slice(0,3)])!=="1,1,2")throw Error("anchor");
if(run(12,initial(2)).bad!==2||run(12,initial(3)).reset!==64||run(8,initial(5)).reset!==64)throw Error("cones");
~~~
This is an exact certificate for the measured 8,192-half-gap panel given its stated colors.