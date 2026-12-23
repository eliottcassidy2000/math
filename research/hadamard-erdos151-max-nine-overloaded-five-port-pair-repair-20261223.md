# Erdős 151 max-nine palette: all three overloaded five-page link types are universally two-anchor repairable

Build on [max-nine unified endpoint tariff](hadamard-erdos151-incidence-nine-unified-four-page-tight-tariff-20261223.md) and the [max-eight three-anchor closure](hadamard-erdos151-all-incidence-eight-palette-selector-three-anchor-20261223.md). The three nine-edge exceptional link types with degree-five port adjacent to too many heavy neighbors (N1,N2,N3 in the preceding catalog) **cannot occur** in a minimal max-incidence-nine nonselector. All 660 distinct relative charts extend simultaneously at their marked codegree-five pair. Together with Fermat's reported exclusion of BOTH old dense types at incidence nine, this reduces the nine new overloaded types to six four-page types. No full max-nine or unrestricted #151 theorem is claimed.

Each of the three links has six neighbors, so a degree-five partner u of v has five shared page vertices W, exhausting both anchor v's neighbors other than u. In u's link the degree-five vertex v can occur in only five hostile types at max incidence nine: N1,N2,N3,N12 and the eight-edge type O2. In all these u has either zero or one extra neighbor outside W. Place the five shared sites in all 120 permutations; additional site, if any, is named 7. Deduplicate identical triangle lists for fixed v link and chosen port. This gives 220 distinct chart lists for each of the three central types.

For each chart delete both anchor vertices, and use the verified universal-extension compiler from the max-eight theorem: enumerate colors of all pairs incident with either anchor; reject monochromatic all-variable triangles; for a triangle with one fixed outside edge, equal variable colors force it to their opposite, and mixed variable colors force nothing. Mark all outside words compatible with the resulting forced-bit masks. Every chart marks every outside word. No precondition on colors of outside edges or adjacency beyond the given chart is imposed. Deleting both vertices in a putative minimal nonselector therefore extends, contradiction.

Complete five-port atlas (canonical order from the two earlier notes):
```json
[
 {
  "id": "N1",
  "n": 6,
  "deg": [
   5,
   4,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ]
  ]
 },
 {
  "id": "N2",
  "n": 6,
  "deg": [
   5,
   3,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    2,
    3
   ],
   [
    4,
    5
   ]
  ]
 },
 {
  "id": "N3",
  "n": 6,
  "deg": [
   5,
   3,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    3
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ]
  ]
 },
 {
  "id": "N12",
  "n": 7,
  "deg": [
   5,
   3,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ]
 },
 {
  "id": "O2",
  "n": 6,
  "deg": [
   5,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ]
  ]
 }
]
```
The enumeration also checked every chart against the possible two-distinguished-port link signature at all five shared sites, but **none was rejected by that filter**, so the universal result does not depend on additional consistency assumptions.

Reproducibility: use the ext(tris,S), perms(a), key(a), unique(a) functions verbatim from the max-eight note and this outer loop:
```javascript
for(const V of atlas.filter(x=>["N1","N2","N3"].includes(x.id))){
  const u=V.deg.indexOf(5);
  const W=V.es.filter(e=>e.includes(u)).map(e=>e[0]===u?e[1]:e[0]);
  const mv=new Map([[u,1],...W.map((x,i)=>[x,i+2])]);
  const tv=V.es.map(e=>[0,...e.map(x=>mv.get(x))]);
  const seen=new Set();
  for(const U of atlas){
    const v=U.deg.indexOf(5);
    const C=U.es.filter(e=>e.includes(v)).map(e=>e[0]===v?e[1]:e[0]);
    const extra=Array.from({length:U.n},(_,i)=>i).filter(x=>x!==v&&!C.includes(x));
    for(const p of perms([2,3,4,5,6])){
      const mu=new Map([[v,0],...C.map((x,i)=>[x,p[i]]),...extra.map((x,i)=>[x,7+i])]);
      const tris=unique([...tv,...U.es.map(e=>[1,...e.map(x=>mu.get(x))])]);
      const k=tris.map(key).sort().join(";");
      if(seen.has(k))continue;
      seen.add(k);
      if(ext(tris,[0,1]))throw Error("failed frozen boundary");
    }
  }
  if(seen.size!==220)throw Error("chart count");
}
```
The replay returns N1=220, N2=220, N3=220, all zero failures.

Roots: [the old two-dense-link frontier](hadamard-erdos151-incidence-eight-two-dense-link-frontier-20261223.md), [degree-five general affine endpoint price](hadamard-erdos151-incidence-nine-unified-four-page-tight-tariff-20261223.md), and [marked partner backbone in Cauchy's max-seven theorem](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70). The five common sites form one physical register; one need not find a separate local repair for each endpoint.

Next: the four-page dense K5-minus-one link and five six-neighbor overloaded link types.
