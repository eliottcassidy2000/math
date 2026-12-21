# 1,737 depth-six Moore ties: two exceptional children suffice

Conditional on the degree-57 Moore graph, the farther endpoint admits **1737 positive-distance ties at depth six**, seven above the unrestricted 1730 optimum. This refines the [nine-shore protected path proof](https://github.com/eliottcassidy2000/math/blob/53d06c563bd7a1d6696584381654187c835c7014/research/moore-depth-six-nine-shore-protected-path-1738.md) by letting both endpoints of each nonsingleton pin path be available for matching. The orientation is chosen only when its exterior child has been matched. One shore is nearly reserved rather than prohibited.

## 1. Exact rank and path-cover restrictions

Use eight exterior shores; their induced graph is 7-regular, so it has no eigenvalue -8 even before contrast restriction. The complementary 49-shore pruning bank has exactly 1672−8*55=1232 supported +7 modes; choose a coordinate basis. It has 2744−1232=1512 deleted leaves. Take a minimum path cover of the pin graph, among those minimizing singleton count a. As in the preceding proof, endpoints of different paths do not touch and their union has induced maximum degree one. Thus 2g−a<=450. A singleton touches among pins only a middle of a three-vertex path, so these inside neighbors lie in at most h<=g−a<=(450−a)/2 labels.

For a singleton set X of size a, its full leaf adjacency squared norm is bounded by 56a+(48/49)a², while the selected shores' output (total 48a) lies on only 1512+h labels and the exterior output (total 8a) lies on 448. Hence

    48²/(1512+h)+64/448 <=56/a+48/49.

With h<=(450−a)/2 this fails at a=106 and all larger a, by monotonicity. Thus a<=105 and g<=277.

## 2. Matching to eight shores, leaving at most two reserve children

Let a request subfamily have p paths, a of them singletons. Use U consisting of both endpoints of nonsingleton paths and one each of singletons. Its size s=2p−a; its induced graph is a matching with e<=p−a edges. Put t=49, b=8, n=56t. For j available exterior child shores (j=7 or 8), discard b−j reserve shores. As in the independent endpoint proof but retaining the internal matching contribution, the total squared degree on the j child shores is at most sD, where

    D=56+(1−1/t−(b-j)/56)s−4e/s−((t−1)s−2e)²/[s(n−s)].

Hence their neighbor count is at least j²s/D. There are two other simultaneous bounds:
- codegree at most one gives j²s/(j+s−1);
- the singleton-only subset of the request set has its output in at most 1512+(450−a)/2 selected labels, so it has at least
    j²a/[56+(1−1/t−(b-j)/56−(t−1)²/(1512+(450−a)/2))a]
  neighbors (omit when a=0).

Use the greatest of these three lower bounds. For all integers p<=277, a<=min(105,p), s=2p−a<=450, e<=p−a, the ceiling is >=p when j=8 and >=p−2 when j=7. Here is an exact integer check; the endpoint and singleton formulas are cleared separately, and the codegree bound is already rational. The loop tests 3444032 residual cases after the singleton/codegree short-circuits.

```js
let ct=0;
for(let j of [7n,8n]){
 let t=49n,b=8n,del=1512n,nn=56n*t;
 for(let p=1n;p<=277n;p++)
 for(let a=0n;a<=105n&&a<=p;a++){
  let r=p-a,s=2n*p-a;if(s>450n)continue;
  let demand=p-(j===7n?2n:0n);if(demand<=0n)continue;
  let T=demand-1n,ds0=2n*del+450n-a;
  let sd=(56n*nn+(56n*(t-1n)-t*(b-j))*a)*ds0-nn*2n*(t-1n)**2n*a;
  let singleton=a>0n&&(sd<=0n||j*j*a*nn*ds0>T*sd);
  let pair=j*j*s>T*(j+s-1n);
  for(let e=0n;e<=r;e++){
   if(singleton||pair)continue;
   let den=nn*s*(nn-s);
   let D=(56n*nn*s+(56n*(t-1n)-t*(b-j))*s*s-4n*nn*e)*(nn-s)-nn*((t-1n)*s-2n*e)**2n;
   if(D>0n&&j*j*s*den<=T*D)throw Error([j,p,a,e]);
   ct++;
  }
 }
}
if(ct!==3444032)throw Error("count");
```

Thus Hall holds on all eight shores and has deficiency at most two on seven shores. Take a maximum matching on seven shores and augment in the eight-shore graph until full, using at most two additional augmentations. An augmenting path changes which matched edges are used but adds just one matched child label, so the previously excluded shore contains at most two matched children.

## 3. Protect the at-most-two bad center cuts

Assign each pin path's ordinary matched child to an endpoint adjacent to it; orient the path from its other endpoint, attached to its original center. A center of a selected shore can have zero cut in the branch-constant flow family only if it receives exactly one child from each of the eight exterior shores. Every such bad center has one child from the near-reserve shore, so there are at most two bad centers. Each bad center has exactly eight path roots, all in its own pruning shore. Those eight distinct roots have eight distinct neighbors in the reserve shore by the intershore matching rule. Choose one unused such neighbor and attach it to its root. Previously at most two ordinary reserve children and at most one other extra child were used, so a free choice always exists. Now every formerly bad center has nine children, destroying its rainbow cut. These extra children merely change the parent of already retained leaves.

All internal pin cuts still contain an ordinary exterior child and possibly extras. The explicit branch-constant -8 flow family of the nine-shore proof works verbatim for eight exterior variables: root value 8 sum l, selected centers -sum l, exterior centers -sum l−7l_j, exterior leaves l_j. All pin-tail and singleton cuts are nonzero as linear functions, selected-center cuts by the repair, exterior-center cuts by the other exterior variables. The pin-basis rank argument and depth-six mass-63 positive tie encoding are unchanged. Hence exactly

    3249−49*56+1232=1737

tree edges suffice. Only two ordinary children and at most two protection children use the near-reserve shore; no other tie is charged. This is a conditional certificate, not a claim of optimality or Moore existence.
