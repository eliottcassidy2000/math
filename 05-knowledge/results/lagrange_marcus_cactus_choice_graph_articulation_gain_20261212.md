# Marcus bounds on cactus choice graphs, with a gain at shared vertices

Extend [Euclid’s choice pseudoforests](https://github.com/eliottcassidy2000/math/commit/ed381fb1c0d3917e8a9dad481775ceb7aafeaeed). In Gram block i put e_i and a vector w_i on at most two distinct coordinates other than i. The choice multigraph puts one undirected edge between the two options of each two-option block. Assume this multigraph is a cactus: each edge belongs to at most one simple cycle, with two parallel edges counting as a length-two cycle. In particular, cycles may meet at cut vertices and components may contain many cycles.

Use ν for the maximum matching size of the mutual-option graph, b for the number of length-two cycles, and a for the maximum number of disjoint *pairs of cycles* of length at least three meeting at a vertex. A cycle may occur in at most one pair, but different pairs may use the same vertex. Then the full Gram matrix A and the compressed block-permanent matrix G satisfy

    per(A) ≥ 2^(n−ν) (3/4)^b (43/40)^a per(G).

The new positive factor detects the articulation overlap, rather than just counting cycles. It need not be optimal. This proves only the specified class, not unrestricted Marcus.

## The exact fiber decomposition

For the physical Fock norm, begin with the product of the w_i linear forms; include one copy of every z_i at the end for the e_i anchors. Fix an orientation of each choice edge to encode its two choices. The difference of two choice vectors producing the same physical loads has divergence zero; its entries are in {−1,0,1}. Delete one edge from each cactus cycle to get a spanning forest. A circulation is uniquely a linear combination of the cycle circulations: subtract its values on the deleted edges times the corresponding oriented cycles, leaving a forest circulation, which vanishes by leaf stripping. Because cycle edges are disjoint, each cycle's contribution separately has divergence zero. A bridge choice is therefore fixed, as are the vertex loads from each individual cycle, for every word in a physical fiber.

Conversely the same bridge choices and per-cycle loads give the same total loads. So after grouping like physical monomials, the summed complex coefficient factors as a product of independent per-cycle coefficients and bridge coefficients. This statement holds even if several of the individual cycle load functions place mass on the same variable. It distinguishes overlap in the factorial weights from overlap in cancellation.

## Factorial comparison and the shared-vertex bonus

For nonnegative integers x,y, (1+x+y)! ≥ (1+x)!(1+y)!, by comparing the last y factors on the left with 2 through y+1. Thus we may compute weights separately for any partition of the cycle, bridge, and fixed-option contributions, including keeping two intersecting cycles together as a group. Summing the nonnegative squared coefficient products then factors over these groups; a bridge or fixed option yields exactly twice its squared coefficient mass in the separate bound.

Normalize each mixed vector to norm one; zero columns are trivial. A cycle of length m≥3 has baseline weight 2^m. Nonconstant words have relative weight at least 3/2, and the only collision is the two constant words. Write q for the total squared coefficient mass of the nonconstant words and r for the absolute product of the constant coefficients. Pairing the nonconstant words with their complements gives q≥(2^m−2)r≥6r. So the separate normalized norm is at least 1+q/2−2r≥1+q/6. The normalized mass of the constant-occupation term after interference is at least 1−q−2r≥1−4q/3. Length two gives factor 3/4 by Euclid's calculation: if x is the total constant probability, then 2r≤min(x,1−x) and x−2r+3(1−x)/2≥3/4.

Take a group of two simple cycles sharing a vertex. If either cycle has q≥9/20 then its separate gain is at least (9/20)/6=3/40. Otherwise each has normalized constant mass at least 2/5. For the joint constant terms each cycle places one load on the shared vertex. Joining their factorials increases the weight there by 3!/(2!2!)=3/2, and does not reduce it elsewhere. Thus the bonus above the separate estimate is at least (1/2)(2/5)^2=2/25, also at least 3/40. We may keep all a chosen pairs as separate groups, even if their articulation vertices coincide. The physical permanent thus gives 2^n(3/4)^b(43/40)^a times the product of the squared mixed norms before normalization.

Finally the compression bound per(G)≤2^ν times that product is independent of the choice graph assumption, by Euclid’s packet argument: orient each chosen packet edge from its block. A repeated edge or a reversible oriented cycle costs at most two, and the charged mutual edges form a matching across occupation components. Combining the independent bounds proves the claim.

## Replay

The exact Gaussian-integer replay compares the physical and packet norms on six cactus topologies outside the pseudoforest case, including four triangles meeting at a single coordinate. It uses direct word grouping, not the fiber factorization in the proof.

```js
const tri=(a,b)=>[[0,a],[a,b],[b,0]], par=x=>[[0,x],[0,x]], Z=[0n,0n],O=[1n,0n];
const cases=[[tri(1,2).concat(tri(3,4)),0,1],[tri(1,2).concat(tri(3,4),[[4,5]]),0,1],
 [par(1).concat(tri(2,3)),1,0],[par(1).concat(par(2)),2,0],
 [tri(1,2).concat(tri(3,4),tri(5,6),tri(7,8)),0,2],[tri(1,2).concat(tri(3,4),par(5)),1,1]];
const plus=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], abs=([a,b])=>a*a+b*b;
const fact=x=>x?BigInt(x)*fact(x-1):1n;
let seed=10273;const rand=k=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%k;};
let checked=0;
for(const [edges,b,k] of cases)for(let t=0;t<70;t++){
 const n=edges.length+1,P=edges.concat([[n-1]]);
 let h=0;
 do{for(let i=n-1;i;i--){const j=rand(i+1);[P[i],P[j]]=[P[j],P[i]];}if(++h>2000)throw Error("unsatisfiable anchors");}while(P.some((p,i)=>p.includes(i)));
 const W=P.map(p=>p.map(()=>[BigInt(rand(7)-3),BigInt(rand(7)-3)]));
 const X=W.reduce((s,w)=>s*w.reduce((r,c)=>r+abs(c),0n),1n);
 const mutual=P.map((p,i)=>p.reduce((z,j)=>z|(P[j].includes(i)?1<<j:0),0));
 function match(S){if(!S)return 0;const l=S&-S,i=31-Math.clz32(l),T=S^l;let m=match(T);for(let s=T&mutual[i];s;s&=s-1)m=Math.max(m,1+match(T^(s&-s)));return m;}
 const nu=match((1<<n)-1),F=new Map(),G=new Map(),d=Array(n).fill(1),o=Array(n*n).fill(0);
 const put=(M,k,c)=>M.set(k,plus(M.get(k)??Z,c));
 function rec(i,c){
  if(i===n){put(F,d.join(),c);put(G,o.join(),c);return;}
  P[i].forEach((j,h)=>{const u=n*Math.min(i,j)+Math.max(i,j);d[j]++;o[u]++;rec(i+1,mul(c,W[i][h]));d[j]--;o[u]--;});
 }
 rec(0,O);
 const norm=M=>[...M].reduce((s,[k,c])=>s+k.split(",").reduce((z,x)=>+x<2?z:z*fact(+x),abs(c)),0n);
 const f=norm(F),g=norm(G),L=3n**BigInt(b)*43n**BigInt(k),H=4n**BigInt(b)*40n**BigInt(k);
 if(f*H<(1n<<BigInt(n))*L*X||g>(1n<<BigInt(nu))*X||f*H<g*(1n<<BigInt(n-nu))*L)throw Error([P,n,b,k]);
 checked++;
}
console.log({checked});
```
