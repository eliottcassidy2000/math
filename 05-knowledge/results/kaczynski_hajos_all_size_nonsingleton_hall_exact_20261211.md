# The largest nonsingleton Hall rectangle is exact at every even port count

2026-12-11. With 2r ports, r≥3, let N=(2r−1)!! and d=2^(r−1)(r−1)!. In the Hamilton-mate graph, the largest incompatible Hall rectangle with both sides of size at least two has total size exactly

    N − 3d/2 + 3.

This turns Euler's eventual formula into an all-size one. Every maximizer has a three-type side, and there are exactly two ways to form that side after its common port edges are contracted: all three matchings of four active ports, or the three matchings of one parity in a bipartite six-port K_(3,3). The other side is their full common incompatible neighborhood. The resulting uniform type cap is sharp even when *all singleton cuts are separately certified*. Assumes fixed types, not an existence theorem for Hajós path packets.

## Four types already force too large a union

The [closed half bound](kaczynski_hajos_close_common_mate_half_bound_20261211.md) gives pair codegree at most d/2. For any four distinct types, a Cauchy–Schwarz bound on the sum of their mate indicators gives union size at least (4d)²/(4d+12d/2)=8d/5. Consider an incompatible rectangle with both sides at least four. Write normalized sizes x≤y, δ=d/N, ρ=1/(2r−2). Then y≤B=1−8δ/5. The matching-connectivity spectral bound gives

    x ≤ g(y) := ρ²(1−y)/[ρ²+(1−ρ²)y].

As in [Hadamard's nonsingleton bound](hadamard_hajos_nonsingleton_hall_codegree_20261211.md), convexity of y+g(y) gives x+y≤max(2ρ/(1+ρ), B+g(B)). For r≥5, δ≤384/945 and ρ²≤1/64, hence

    g(B)/δ ≤ [(8/5)/64]/[1−(8/5)(384/945)] < 1/10.

Therefore B+g(B)<1−3δ/2. The other endpoint 2ρ/(1+ρ)≤2/9 is also strictly below 1−3δ/2. At r=4 direct rational substitution gives N(B+g(B))=2313/65<36 and the other bound 30<36. At r=3 any pair already has union at least 12 of the 15 types, so a rectangle with both sides at least four is impossible.

If the smaller side has size two or three, the pair half bound itself gives large-side size at most N−3d/2. Thus an extremizer must use three types with mate union exactly 3d/2. This value is attained by the three completions on four fixed free ports, by [common-port contraction](kaczynski_hajos_common_port_contraction_overlap_20261211.md).

## The two equality motifs

For three types with that union, all three pair codegrees must be d/2: Cauchy–Schwarz is otherwise strict, and equality also means every mate in the union occurs in exactly two neighborhoods. Fix one type as base. Each changed support on its edges has size two or three. Two size-three supports meet in at least two indices: if only one index were common, no new edge can be shared (new edges join distinct changed base edges), and their pairwise difference would exceed three. A size-two support must similarly be contained in any size-three support. Two size-two supports intersect. Thus after common contraction there are at most four active edges. The labelled finite check below finds one triple containing the fixed base at two active edges, four at three active edges, and none at four. The four are exactly the parity triples on bipartitions of six ports that make the base bipartite (there are four such unordered bipartitions). Each parity triple attains union 3d/2 by the six-port parity cut.

```js
const matching=S=>S.length?S.slice(1).flatMap(v=>
 matching(S.filter(x=>x!==S[0]&&x!==v)).map(A=>[10*S[0]+v,...A])):[[]];
function pc(x){let n=0;for(;x;x&=x-1n)n++;return n;}
for(let s=2;s<=4;s++){
 const V=matching(Array.from({length:2*s},(_,i)=>i)),N=V.length;
 const B=V.map(x=>V.reduce((m,y,j)=>{
  const A=Array.from({length:2*s},()=>[]);
  for(const e of x.concat(y)){const u=Math.floor(e/10),v=e%10;A[u].push(v);A[v].push(u);}
  const H=new Set([0]),Q=[0];for(let i=0;i<Q.length;i++)for(const u of A[Q[i]])if(!H.has(u)){H.add(u);Q.push(u);}
  return H.size===2*s?m|(1n<<BigInt(j)):m;
 },0n));
 const d=pc(B[0]);let hit=0;
 for(let i=1;i<N;i++)for(let j=i+1;j<N;j++){
  if(V[0].some(e=>V[i].includes(e)&&V[j].includes(e)))continue;
  if(2*pc(B[0]|B[i]|B[j])!==3*d)continue;
  hit++;
  if(s===3){
   const E=[...new Set(V[0].concat(V[i],V[j]))];
   const Y=new Set(E.filter(e=>e<10)),X=new Set([0]);
   for(const e of E){const a=Math.floor(e/10),b=e%10;
    if(Y.has(a))X.add(b);if(Y.has(b))X.add(a);
   }
   if(E.length!==9||X.size!==3||Y.size!==3||[...X].some(a=>Y.has(a)))throw Error("nonbipartite triple");
  }
 }
 if(hit!==[0,0,1,4,0][s])throw Error("triple census");
}
```

## Sharpness of the cap conditional on singleton tests

The rectangle theorem implies that if every type has mass at most 1/(N−3d/2+3), verifying all singleton cuts suffices. To see that this cannot be improved, take an extremal triple A, let U be its mate union and T be its complement of size B=N−3d/2. Every type of U is adjacent to exactly two of the three A-types. For any type v outside A, the half bound gives
     
    2|N(v) intersect U| = sum_(a in A) |N(v) intersect N(a)| ≤ 3d/2,
     
so v has at least d/4 mates in T.

Put left mass c on each A-type and (1−3c)/(N−3) on the others. Put right mass c on each T-type and (1−Bc)/(3d/2) on each U-type. Start at c₀=1/(B+3). All masses are at most c₀, and all singleton inequalities are *strict*: left A-types see mass 2c₀; other left types see at least (d/4)c₀; right U-types see at least 2c₀; right T-types see exactly dB c₀/(N−3)>c₀. The last inequality holds at r=3 by direct substitution and for r≥4 since B/N≥11/35 and d≥48. Thus for rational c slightly greater than c₀ these assertions persist, all masses are at most c, and the A×T cut violates Hall because its two masses sum to (B+3)c>1. Clearing denominators gives actual packet multiplicities. So no larger uniform cap makes singleton checks sufficient in general.
