// Run with node; no dependencies. See heraclitus_native_newton_bipartization_distance_petersen_20261215.md.
"use strict";
const edges = Array.from({ length: 5 }, (_, i) =>
  [[i, (i+1)%5], [i+5, 5+(i+2)%5], [i, i+5]]).flat();
const dist = Array(16).fill(0);
for (let j = 1; j < 3**10; ++j) {
  let q = j;
  const s = Array.from({ length: 10 }, () => {
    const bit = q % 3; q = Math.floor(q/3); return bit === 2 ? -1 : bit;
  });
  ++dist[edges.filter(([u,v]) => s[u]+s[v] !== 0).length];
}
let maxCut = 0;
for (let j = 0; j < 2**10; ++j) {
  maxCut = Math.max(maxCut, edges.filter(([u,v]) => ((j>>u) ^ (j>>v)) & 1).length);
}
if (dist.slice(0,3).some(Boolean) || dist[3] !== 30 || maxCut !== 12) throw Error("Petersen replay failed");
console.log({ minDistance: 3, minimizers: dist[3], maxCut, dist });
