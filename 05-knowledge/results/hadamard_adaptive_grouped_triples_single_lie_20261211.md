# Adaptive grouped triples with one corrupt report

For c>=3 orientation components and grouped scalar probes of at most three components, the exact worst-case adaptive budget with one adversarially corrupt reply is
\[
\left\lceil\frac{2c}{3}\right\rceil+1.
\]
The construction uses only the projective sign information supplied by a valid grouped scalar. It makes a concrete next step beyond Parmenides's four-report range. It does not apply to raw single coefficients.

## Lower bound: the last report is not useful on a still-ambiguous truthful prefix

Fix a truthful orientation. If its transcript through the penultimate report also admits a distinct orientation with at most one lie, the last reply can always be made indistinguishable: use the second orientation's truthful last reply, which the first orientation can match using its still-unused lie. If the algorithm stops earlier it must already rule out every alternative with one lie. Thus on any truthful branch of a worst-case budget M, by at most M-1 reports every single-component flip must have changed at least two replies. At least 2c group incidences are needed, at three per report. This gives the lower bound.

## Upper bound: the dual graph of triple reports

For c=3 repeat the full group three times. For c=4 use three anchored triples in which every nonanchor occurs twice; for c=5 use two anchored triples covering disjoint nonanchor pairs, each twice. At most one lie, if nontrivial, creates a disagreement between two reports on a marked relative sign. At most those two reports can be faulty, hence at most two candidate orientations remain; a final pair separates them.

For c>=6 write c=3k+s, s in {0,1,2}. Start with a simple cubic 3-edge-connected graph on 2k report vertices. It can be the even cycle with opposite vertices linked by a matching; any cut crossing just two cycle edges is a proper cyclic interval, crossed by that matching. Subdivide s distinct edges once. The result has c edges and 2k+s=ceil(2c/3) vertices. Place the sign components on its edges; at each report vertex read the projective signs of its two or three incident edges.

Give each reported sign vector an arbitrary global orientation. On an edge, compare the two reports by multiplying the reported signs at its endpoints. Changing a report orientation flips a cut of these edge mismatches. If all reports are truthful the mismatch vector is itself a cut, and the signs assemble uniquely up to global reversal. Any valid corrupted report of size two or three, after possibly reversing its representative, differs from truth at exactly one incidence. Its syndrome modulo cuts is therefore the class of a single edge. A one-edge class is not zero (there are no bridges). Two edges yield the same class exactly when they are a two-edge cut, which here happens only for the two halves of one subdivided parent edge. To see the latter, deleting edges from distinct parent edges leaves the cubic core connected and leaves each subdivision vertex attached to it.

So a nonzero syndrome names either one edge or the two half-edges of one parent. All other signs are determined up to the common sign: the untouched reports on the complement of that edge class agree on the connected core, and the candidate incidence corrections only change the reported entries on the class. Read the one or two ambiguous edge signs together with a known outside anchor in one final group of size at most three. The error budget has been spent, so this report is truthful. An invalid report (a scalar outside its known answer alphabet) instead spends the lie visibly and can be repeated once.

The report graph is dual to the nonadaptive cut graph: components are edges, not vertices. A cubic report is special because a bad projective triple changes at most one incidence after a local gauge reversal. This is why the one-lie syndrome can be isolated with only one more triple; it is not an argument for arbitrary group size.
