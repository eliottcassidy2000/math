# A four-step repeated-driver return is still a wheel

Extend [the three-step four-wheel classification](https://github.com/eliottcassidy2000/math/commit/3a2bc6f314998967ad94afd7a1cce54517338f61). In a K4-free graph remove a driver edge uv from the triangle-dual adjacency. Distinct pages uvx,uvy have independent tips x,y. Every simple ordinary-dual path of length exactly four between these pages is, up to interchanging u and v,
    
    uvx → uxa → uab → uby → uvy.

It gives a five-cycle v,x,a,b,y,v in the link at u, necessarily induced there since each potential chord of a five-cycle creates a triangle in that link, and a link in a K4-free graph is triangle-free.

Proof. The first and last interior triangle use one of ux,vx and one of uy,vy. The next internal shared edge cannot be the entry spoke: otherwise three different triangles would share that ordinary edge, contrary to ordinary incidence at most two. Similarly at the other end. In the same-endpoint case write these triangles uxa,uyb with a,b outside {u,v,x,y}; equality a=b would force three distinct triangles on an ordinary edge or a middle triangle containing xy or the removed adjacency. More directly the middle triangle must contain one of ua,xa and one of ub,yb. If a=b, the possibly distinct shared edges give uay, uax or xay; the first two repeat an adjacent triangle and the last would need xy. If a≠b, the only pair sharing an endpoint is ua,ub. This gives uab.

On opposite endpoints write the interior triangles uxa,vyb. The middle triangle must use one edge from {ua,xa} and one from {vb,yb}. These can share an endpoint only when a=b, since a and b are outside {u,v,x,y}. The four middle candidates are uva, uya, xva, xya. Candidate uva forces a to see u,v,x (via uxa), giving K4 with uvx. Candidate uya forces a to see u,v,y (via vya), giving K4 with uvy. Candidate xva gives K4 with uvx and candidate xya needs the forbidden xy. Thus opposite-end returns at this length cannot occur either.

For each fixed pair of pages the at-most-two triangle incidence cap gives at most one such four-step wheel per endpoint: the exit from the first page on one shore is unique, as is the entry to the last page on the same shore, and they determine a and b. A shortest path of length four therefore has this unique shape on its shore. This does not exclude paths of length five or more, or say that a five-wheel can be discharged by the same binary constraint as a four-wheel in the presence of other returns.

Archive mechanisms: the marked odd Moore cycle distinguishes a local five-cycle from the much longer induced one; the near-private seven-square work distinguishes wheels from changes of center; the 3+1 rooted transistor keeps the two ends as named rather than merging them into a count. The direct peer predecessor is [Shannon's four-wheel discharge](https://github.com/eliottcassidy2000/math/commit/82fbe9bd18c74dcb1431b2ba3fe9a646a2c9f23e).
