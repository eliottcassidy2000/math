# Erdős #600: independent triangle fibres and the exact thin-fibre cost

A cap-one host here means every edge is in exactly one triangle. A cap-two graph requires each edge in one or two triangles. This note extends [linked donor clones](https://github.com/eliottcassidy2000/math/blob/942b8d63d42527a3a55f36590e44a418df530829/research/erdos600_adjacent_donor_full_clone_ledger_20261213.md) beyond one copy per donor, by permitting incomplete bipartite contacts. The old [cross-wing tensor](https://github.com/eliottcassidy2000/math/blob/5836b607df0a6ad732917e918bc1528ec93c3e17/05-knowledge/results/euler_erdos592_binary_only_tensor_ramsey_recursion_20261212.md) likewise keeps whole contact matrices, but does not give this factorization. Here the mechanism comes instead from unique old pages.

Give each old vertex v a nonnegative number w(v) of copies. Allow edges only over old edges, no edges within a fibre. Write F(a,b,c) for the cap-two maximum in a tripartite graph with those class sizes; empty classes give zero. Then the **exact maximum for the projection with these multiplicities** is the sum of F(w(u),w(v),w(z)) over old triangles uvz. Indeed, a new triangle must project to an old triangle, and each new edge projects to an old edge belonging to exactly one old triangle. The local graphs may share vertices but neither edges nor pages. This proves both the upper bound and simultaneous attainment. If old arrows made each old triangle cyclic, pulling them back makes each new triangle cyclic. This gluing fails for hosts where old edges have multiple pages.

## Thin tables

For one singleton and any page cap r≥1, let M=min(bc,rb,rc). Then the exact local maximum is M+min(b,M)+min(c,M). The B–C graph has degrees at most r, and the singleton sees exactly the active vertices of that bipartite graph in a covered solution. To attain all three maxima, take any M-edge bipartite graph minimizing the sum of squared degrees over the two shores. Transferring one edge from a higher- to a lower-degree vertex whenever the difference is at least two balances both shores: such a private neighbor exists and the opposite shore is unchanged. The balanced graph has degree ≤r and the required counts of active vertices.

For two centers, cap two, and 1≤b≤c, the exact local maximum is
```
F(2,b,c) = min(4b+2c, 6b+c, 10b),
```
except F(2,1,1)=5. Let p count A–B edges, t count triangles, and s_B,s_C count vertices with exactly one A neighbor. Then p≤2b−s_B and t≤2p. Write m for B–C edges. Every singly witnessed B–C edge has an endpoint of A-degree one. Each such endpoint is incident to at most two B–C edges, by the cap on its unique A edge. Thus 2m≤t+2(s_B+s_C) and m≤2b+s_C. Counting A–C edges by 2c−s_C gives the first bound.

For each C vertex take its link on A and B (empty links permitted). Its incident-edge count is the number of nonisolated vertices of the link. This is at most the link-edge count plus its number of nontrivial components. There are at most two such components, and whenever there are two, both A vertices occur and some B vertex in the link has A-degree one in the whole graph. Otherwise every B vertex in the link would connect to both centers. Charge the extra component to a triangle using the unique A edge of a singly attached B vertex. Different C vertices charge different triangles, so there are at most 2s_B charges. The total edge count is at most p+t+c+2s_B ≤6b+c. Finally both A–C and B–C edge counts are at most t, which gives p+2t≤10b.

If b≤c≤2b and c≥2, make both centers adjacent to all B and C vertices, and take a balanced 2b-edge B–C graph by the preceding minimization. Every vertex has positive B–C degree at most two, and every B–C edge has exactly two pages. If 2b≤c≤4b, give each B vertex two slots. Each slot takes either one C copy linked to its B vertex and both centers, or two C copies each linked to that B vertex and a different single center. This gives exactly c C vertices and 6b+c edges, and each A–B edge has two pages. For c≥4b use the fully split profile and isolate the surplus. The exceptional five-edge case is the entire K_(2,1,1).

**Strict separation from binary clones.** In a disjoint union of N old triangles at unchanged order n=3N, any projection with multiplicities ≤2 produces at most 2n edges: each occupied local block has at most twice its total multiplicity. In contrast place (2,b,b), b=floor((n−2)/2), on one old triangle and isolate the remainder. This gives 6b>2n for N≥4 (at N=3 there is equality), with edge density approaching three per vertex. The remaining obstruction is not local gluing, but obtaining enough high-scoring fibres at fixed total mass in dense hosts. This example does not settle either limit in Erdős #600. Next: solve F(3,b,c) or obtain an improving multiplicity assignment in a high-density bounded-gap core.

## Replay

The following compares the formulas with all possible closed triangle subsets in the stated small boxes (108,121 candidate subsets below the incidence cap). Rejection of forced but unselected triangles is needed; summing only the nominated degrees would miss them.

```js
let checks=0;
for(let a=1;a<=2;a++)for(let b=1;b<=3;b++)for(let c=b;c<=8;c++){
 const q=a*b*c;if(q>18)continue;
 const M=(a===1?Math.min(b*c,2*b,2*c):0);
 const want=(a===1?M+Math.min(b,M)+Math.min(c,M):b===1&&c===1?5:Math.min(4*b+2*c,6*b+c,10*b));
 const E=[];for (let i=0;i<a;i++)for(let j=0;j<b;j++)for(let k=0;k<c;k++)E.push([i*b+j,a*b+i*c+k,a*b+a*c+j*c+k]);
 let got=0;const deg=new Uint8Array(a*b+a*c+b*c);
 // Any valid graph is a union of its triangles. A union may imply extra triangles,
 // so a lower bound search must reject unselected triangles whose edges all appear.
 got=0;
 function exact(i,e,mask){if(i===q){checks++;for(let k=0;k<q;k++)if(!(mask>>k&1)&&E[k].every(x=>deg[x]>0))return;got=Math.max(got,e);return;}
 exact(i+1,e,mask);const s=E[i];if(s.some(x=>deg[x]===2))return;
 let d=0;for(const x of s)if(deg[x]++===0)d++;
 exact(i+1,e+d,mask|(1<<i));for(const x of s)deg[x]--;
 }
 exact(0,0,0);if(want!==got)throw [a,b,c,want,got];
}
console.log(checks);
```
