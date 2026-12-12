# Guarded pentagons on slopes: a power saving for the quartet density

For n labels in the transitive determinant fiber, let R(n) denote the minimum number of distinct signed rooted-quartet reads up to reversal. The sparse-guard argument and the pentagon obstruction give leading density 4/5. Combining [Hadamard's three-direction carrier](https://github.com/eliottcassidy2000/math/commit/91cf18b674c377cc3f1359c1bf653ebc23849a43) with a quantitative matching theorem gives

    (4/5) binom(n,2) <= R(n)
    R(n) <= (4/5) binom(n,2) + O_epsilon(n^(15/8-1/296+epsilon))

for every epsilon>0, at all sufficiently large n. In addition, the packing can be posed on only q-4 slopes rather than Theta(q^4) individual comparisons on an affine q by q board.

## The smaller carrier

Work in F_q^2 for an odd prime q>=11. Use horizontal, vertical and slope-one comparisons as anchors. Normalize c=1 in Hadamard's template, with guard cycle

    (0,0), (x,0), (x,y), (1,y), (1,1).

Require x,y nonzero, distinct, neither equal to one, and x+y!=1. The complementary pentagon has slopes, in its step-two edge indexing,

    y/x, y/(1-x), (1-y)/(1-x), y, 1/(1-x).

Use a template only if its five slopes are distinct and all belong to the q-4 finite slopes outside {0,1,2,1/2}. Slope 2 and 1/2 are set aside as extra anchors. Form the uniform multihypergraph on these slopes with one edge for each template (x,y).

Each fixed good slope has degree 5q-O(1). For any of the five roles, specifying the slope gives a line in (x,y); it has q points. The forbidden parameter lines x=0,1, y=0,1, x=y, x+y=1 do not contain this line for a good slope. Fixing any other role's value gives a distinct line (or a parallel line), and therefore excludes at most one point per forbidden value. The equalities of two slope roles, away from already forbidden parameters, are x=1/2, y=1/2 and irreducible bilinear curves. The two extra forbidden slopes remove the only coincidences of the specified-slope lines with those extra lines: x=1/2 in role 5 and y=1/2 in role 4. Each irreducible bilinear curve meets a line in at most two points. For clarity the potentially nontrivial curves are y(1-x)=x, y(1-x)=1, and y(2-x)=1. Therefore each role loses at most a constant number of points, and the roles are disjoint after enforcing distinct slopes. Two given distinct slopes in two specified roles give two distinct lines, so the multihypergraph codegree is at most 5*4=20, including repetitions of unordered five-sets.

Each chosen template lifts to a literal block of guarded pentagons: translate by every vector of F_q^2 and dilate by one representative of each nonzero scalar modulo sign. For every one of its five distinct slopes, the unordered difference vector of its edge ranges over all representatives of that direction; the translations then give every physical comparison of that difference exactly once (odd characteristic). Thus a slope-space matching lifts to disjoint pentagons on entire directions. The three step-one directions stay anchored.

## Quantitative read bound

Apply Theorem 7.1 of [Kang, Kühn, Methuku and Osthus](https://web.mat.bham.ac.uk/D.Kuehn/KKMOarxiv1.pdf) to this 5-uniform near-regular multihypergraph. Here N=q-4, D=5q, codegree bound C=20, and degree deviation O(1), so their hypotheses hold with a fixed positive gamma, mu and regularity exponent 1/2. For any 0<eta<1/148, at most O(q^(3/4-eta)) slope vertices remain uncovered. Each slope has q^2(q-1)/2 comparisons. Adding the five excluded directions therefore leaves O(q^(15/4-eta)) comparisons outside the covered pentagons.

Read a tree of four probes within each covered pentagon. Read one tree tying all remaining comparisons, which contain the horizontal and vertical grid and hence form a connected line graph. A distinct pentagon flip relative to the anchor flip creates an induced C5 in the order-disagreement graph or its complement, impossible for two total orders. With L leftover comparisons the total read cost is at most (4/5)binom(q^2,2)+L/5. This turns the slope matching error into O(n^(15/8-eta/2)) at n=q^2.

For arbitrary large n take a prime q <= sqrt(n) within O(n^(0.525/2)) of sqrt(n), by [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532) (use the interval just below sqrt(n)). Add all comparisons incident to the remaining n-q^2 vertices to the anchor component. They cost O(n(n-q^2))=O(n^1.7625) extra, smaller than the matching error. Taking eta arbitrarily close to 1/148 yields the stated bound. This is a quantitative zero-noise order-promise result, not a noisy or general-tournament bound.

## Finite checks

The replay verifies the slope degrees and multiplicity bound through prime q=257, and checks one literal lift without duplicates at q=11,13,17. The asymptotic matching bound is not inferred from these checks.

```js
function inspect(q){
 const mod=x=>(x%q+q)%q, I=Array(q), good=[], deg=Array(q).fill(0), C=new Map();
 for(let i=1;i<q;i++)for(let j=1;j<q;j++)if(mod(i*j)===1)I[i]=j;
 let first=null;
 const ok=s=>s!==0&&s!==1&&s!==2&&s!==I[2];
 for(let s=0;s<q;s++)if(ok(s))good.push(s);
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
   if(x===0||y===0||x===1||y===1||x===y||mod(x+y)===1)continue;
   const a=[mod(y*I[x]),mod(y*I[mod(1-x)]),mod((1-y)*I[mod(1-x)]),y,I[mod(1-x)]];
   if(a.some(s=>!ok(s))||new Set(a).size!==5)continue;
   if(!first)first=[x,y];
   for(const i of a)deg[i]++;
   for(const i of a)for(const j of a)if(i<j){const h=i*q+j;C.set(h,1+(C.get(h)||0));}
 }
 const d=good.map(s=>deg[s]), c=Math.max(0,...C.values());
 if(c>20||d.some(x=>x>5*q||x<5*q-150))throw Error([q,d,c]);
 if(q<=17){
   const [x,y]=first,P=[[0,0],[x,0],[x,y],[1,y],[1,1]],seen=new Set();
   for(let h=1;h<=(q-1)/2;h++)for(let u=0;u<q;u++)for(let v=0;v<q;v++){
     const A=P.map(([a,b])=>mod(u+h*a)*q+mod(v+h*b));
     for(let j=0;j<5;j++){
       const a=A[j],b=A[(j+2)%5], k=Math.min(a,b)*q*q+Math.max(a,b);
       if(seen.has(k))throw Error("duplicate lift");seen.add(k);
     }
   }
   if(seen.size!==5*q*q*(q-1)/2)throw Error("incomplete lift");
 }
 return [q,good.length,Math.min(...d),Math.max(...d),c];
}
console.log([11,13,17,31,61,101,257].map(inspect));
```
