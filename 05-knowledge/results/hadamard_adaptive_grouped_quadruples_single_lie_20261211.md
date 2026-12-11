# Adaptive one-lie quadruples: organize the report graph by its nontrivial cuts

With c>=4 sign components and grouped probes of size at most four, the exact adaptive budget for one adversarially corrupt reply is
\[
\left\lceil \frac c2\right\rceil+1.
\]
For c<=8 use the two-report and double-width constructions of Parmenides and Heraclitus. This note handles c>=9. The lower bound is the same truthful-prefix argument as for triples: before the last reply, a possible singleton flip must already disagree twice, so the preceding groups have at least 2c incidences.

## A general report-graph criterion

Let a simple core graph have max degree r and min degree at least three, with every cut having at least two vertices on each side of size >r. Put components on edges, and ask for their relative signs on each vertex star. Choose arbitrary signs for each projective report. Edge mismatch vectors are compared modulo cut vectors, since reorienting one report toggles its star.

A single corrupt report can be represented by toggling at most floor(deg(v)/2) incidences at its vertex v. Suppose two candidate corrupt reports at u and v give the same cycle syndrome. The symmetric difference of their incidence edge sets is a cut of size at most r. Thus it is empty or a full star. If u and v are different, the symmetric difference cannot be the star of a third vertex (simplicity gives it at most two incident edges from the two candidate stars). It cannot be the star of u or v either: at such a vertex it has at most floor(deg/2)+1<deg edges. So the symmetric difference must be empty, and the actual toggled subset then lies in the intersection of the two stars, at most one edge. If u=v, the only extra ambiguity is complementation in that star, which gives exactly the same projective correction. An empty syndrome cannot mask any nontrivial corruption for the same reasons.

This means that a syndrome either identifies a unique corrected orientation or leaves ambiguity only at a single edge. One final read with that edge and a clean anchor resolves it. The logic also survives subdividing a single edge once: collapse that two-edge path to its parent by XORing the two mismatch bits. The quotient by cuts is unchanged. A corruption at the new degree-two report maps to a one-edge syndrome. A multiple-edge correction at a core vertex lifts uniquely, while a one-parent-edge ambiguity can involve its two halves. The remaining graph after deleting that class is connected on its core vertices. A final probe with those halves and one clean anchor still fits. An invalid scalar directly identifies the faulty report and can be repeated.

## Apply to quadruples

For c=9 take K5 minus one edge. It has five report vertices, degree three or four, and every nontrivial cut has size at least five (check its two-vertex side). This gives five fixed reports plus at most one repair.

For even c=2m>=10 take the square of the cycle C_m, meaning that each vertex joins its first and second neighbors in both directions. It is simple and 4-regular. In any nontrivial cut, let R be the number of color changes around the cycle. If R>=6 the nearest-neighbor edges already suffice. If R=2, both runs have length at least two, so four second-neighbor edges also cross. If R=4, at least two second-neighbor edges cross: their crossing number is even, and zero would force the coloring to be constant or alternating (the alternating case has R=m>=5). So every nontrivial cut has size >=6. Its m stars give the desired budget with one more repair. For odd c=2m+1>=11 subdivide one edge of this core, using m+1 initial reports and at most one diagnostic. This proves the exact budget.

The proof's role of four is transparent: two possible bad incidences require excluding all nontrivial cuts of size <=4, while allowing the singleton stars as gauge changes. This is a cut criterion, not a requirement that the whole report graph have edge connectivity five.
