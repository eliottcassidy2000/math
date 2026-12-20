# Exact book and coverage caps when the B shore has whole bundles

Use the #600/#1033 shared-host model from [the integral B-load result](https://github.com/eliottcassidy2000/math/commit/6cea5a7d89ffae830f5ef0363aafa9456e1f42ab): disjoint shores A,B,C have sizes a,b,c, the B×C graph is complete, each A vertex chooses s≥1 neighbors in B and h≥1 in C. Here assume s divides b, but **do not assume b divides as**. Put d=b/s and 1≤h≤c.

The minimum possible maximum number of triangles on any edge is
```
max(s, h, ceil(h ceil(a/d)/c)).
```
More strongly the least possible maximum on B×C is ceil(h ceil(a/d)/c) and the greatest possible minimum there is floor(h floor(a/d)/c), attained simultaneously. Full B×C coverage is equivalent to h floor(a/d)≥c. The same construction minimizes the maximum triangle-degree on each shore simultaneously.

For the bounds a most loaded B vertex has at least ceil(as/b)=ceil(a/d) A-neighbors. It distributes at least h ceil(a/d) triangle incidences among c spines. The least loaded has at most floor(a/d), yielding the opposite bound by pigeonhole. Each A−B edge carries h pages and each A−C edge carries s. For attainment split B into d bundles of size s. Divide the A vertices into d groups of size floor(a/d) or ceil(a/d) and connect each group to its own bundle. Order all A vertices consecutively by group; assign each h successive cyclic C positions in one uninterrupted stream. An individual vertex encounters h distinct C positions. A group of m vertices fills a single cyclic interval of length mh, so every B vertex in that bundle sends floor(mh/c) or ceil(mh/c) pages to each C. Across all groups the total C degrees differ by at most one. The triangle-degree at A is sh, at B is h times its A-degree, at C is s times its A-degree, proving the simultaneous minima by averaging. Zero-sized groups are allowed.

Example (a,b,c,s,h)=(9,6,3,3,2): B×C has average exactly 3, but some B vertex has five neighbors, so one of its spines necessarily has four pages. The realized B×C counts all lie between two and four. The two ceilings are genuine even with a complete B×C host. An independent loop over all a≤30,b≤18,c≤14 and allowed s,h checked 182,700 constructions and the asserted extremes. These bounds are for this shared-host model and do not settle either Erdős problem.
