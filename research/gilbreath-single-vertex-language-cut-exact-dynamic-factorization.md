# Exact dynamic factorization of wheel languages at single-vertex cuts

Extend the [bidirectional nondeterministic language gluing](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md) and the [exact boundary composition](https://github.com/eliottcassidy2000/math/blob/c556fef47b58e541e02b07899fc31bf32c600554/research/gilbreath-fixed-large-probe-unimodular-seam-observability.md). Fixed overlapping windows are not essential: a single vertex at a cut in a layered language graph is an exact Cartesian gluing boundary. This gives a second, dynamic global proof at the same successful finite cutoff3001, and a very small-width proof at3761.

## 1. Factorization criterion and exact split

A layered graph represents a finite fixed-length word language. At cut k its prefix/suffix relation is the Boolean matrix M(u,v)=1 iff the prefix u and suffix v concatenate to an accepted word. A single graph vertex in that layer gives every prefix reaching it access to every suffix from it, so the language is exactly the Cartesian product of the left and right languages. Both factors may be retained independently until their future update cones meet. More generally, exact factorization is the condition that this matrix is a full rectangle on its nonzero rows and columns. Multiple cut vertices do not automatically imply dependence; the one-vertex test is a sufficient direct certificate. No conclusion is drawn from individual marginal support counts.

If every accepted word has a fixed prefix or suffix (a single common label in each corresponding layer), it can be trimmed. Any path segment in the retained subgraph extends to the fixed portions, because every old vertex was on a complete path. Replace the first retained layer by the union of its outgoing edges and identify all retained terminal vertices. This represents exactly the projected middle language; to reconstruct the original, prepend/append the fixed labels. In particular it does not assume independence of arbitrary unfixed symbols. The reference word is a member of the language, so fixed labels equal the reference.

## 2. Dynamic global update

Start with independent arithmetic ambiguity blocks between forced prime ranks. Build their exact gap-word languages. At every time retain a sorted list of disjoint active intervals, each carrying its complete word language; fixed locations outside are reference row values. Before updating, merge touching intervals by concatenating their independent languages through a single common endpoint, exactly because one adjacent-difference output may then see both. Non-touching intervals have disjoint one-step influenced outputs and can evolve independently.

For each active interval, adjoin the two known reference neighbors (one on each side, where they exist); apply the exact nondeterministic fold transducer, then minimize its incoming and outgoing structural language signatures. Split at any one-vertex internal cut, trim fixed prefixes/suffixes in each factor, and discard singleton factors. This is an induction on the complete language of the global row: concatenation before joint interaction, exact fold, exact split and trimming after update. The fixed outside background advances by the literal reference fold. No approximation or arbitrary cap is used. In particular the procedure does not need the earlier fixed-width overlapping-window proof or a bound on how long any initial perturbation survives.

This is an operational arithmetic tensor gluing: the prime rank fixes the raw input join, the current integer language retains exactly the interaction, and deterministic fixed background becomes an independent context. Splitting is licensed by a full Boolean prefix/suffix rectangle (witnessed by one node), not simply by pairwise counts. It also explains why a large state product need not enter the next computation: once a cut has a single state, old ambiguity histories have actually lost their correlation across that cut, so can be discarded exactly.

## 3. Verified finite all-completion results

Use the same two indexed endpoint primes and mod4 ending word, and wheel model as in the earlier reports. No supplied height cap or additional anchors. The initial group intervals are the independently variable subwords within the genuine arithmetic ambiguity blocks, after fixed trim.

| cutoff | initial groups | all groups gone by depth | peak factor vertex count | peak layer width | factor fold operations | interaction merges | nontrivial dynamic splits |
|---:|---:|---:|---:|---:|---:|---:|---:|
|3761|821|129|387|23|22894|91|14|
|3001|10412|168|40714|2359|248312|3193|493|

At cutoff3761 this dynamic language proof never needs width above23, versus the earlier whole interacting group enumeration of up to252 configurations. Those are different cost units; no equality of width with configuration count is claimed. At cutoff3001 the maximum width2359 matches the fixed-window result, but there is no external stitching assumption or separately chosen set of output windows. All groups disappear globally at168. It gives an independently organized proof of the million-gap finite wall in the same wheel model. As established previously the earliest reference is binary by168 and the first168 raw gaps are common, with leading wall1.

At P3001 the remaining active groups after 25,50,75,100,125,150 steps are 3926,912,211,37,8,3 respectively. These are residual *languages*, not the number of possible global tapes or a probabilistic contraction estimate.

## 4. Exact dynamic replay pseudocode

Reuse the setup, exact foldNFA, reverse/suffix minimization, make and count functions in the [3001 proof](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md).

```
reference := half-gaps of the earliest candidate chain
groups := list of exact arithmetic NFA languages between forced labels

splitTrim(G,lo):
  split at every internal layer having exactly one vertex
  for each independent factor:
    find first and last label layer with more than one possible label
    discard a factor having no such layer
    trim its fixed prefix and suffix
    replace retained first layer with union of all outgoing edges
    merge retained terminal vertices into a single terminal
    minimize via suffix, reversed-suffix, suffix
    return the resulting factor at its shifted global interval

while groups nonempty:
  nextReference := absdiff(reference)
  concatenate groups whose intervals touch
  for each resulting group:
    prepend reference[lo-1] if it exists
    append reference[hi] if it exists
    apply foldNFA then exact bidirectional quotient
    splitTrim on the new influenced interval
  replace groups with all returned factors
  reference := nextReference
```

Concatenating two language graphs with one initial and one terminal vertex simply replaces the earlier graph's terminal row with the later graph's initial row and appends its other layers. The width guard of20,000 raw states per layer was not triggered in these two successful runs. The test horizon was256. Trimming and splitting do not require reconstructing any unspecified interior prime value. The fixed background is the earliest reference; ordinary exact byte arithmetic suffices here since all candidate gap heights in these tests are below255. Independently check the common reference binary row and the initial leading wall as in the previous report.

## 5. Frontier

This exposes a well-defined object whose state is an exact residual integer language and whose composition is marked boundary interaction. It gives a principled way to lower computational state counts without prematurely averaging the arithmetic input. The remaining proof target is still uniform extinction of these genuine prime-ending constrained languages (or a sufficiently strong independent arithmetic bound), not merely finite compressibility. The abstract seam operation does not itself prove any arithmetic height estimate for absolute shtuka.
