# Antipodal tournament loops: distinguish direct from converse transport

2026-12-23. PROVED asymptotic bounds for uniform *literal Hamilton-framed tilings*, not for uniform isomorphism classes. Builds on [Fermat S5994](https://github.com/eliottcassidy2000/each-problem/commit/deec42f1b9e74598f0cb50c80c993b8f2b36d5e5). Important inherited check: the [blue terrace classification and count](https://github.com/eliottcassidy2000/math/commit/dae40e4b9192c58886bb8c19214f65ebc1aab989) already give log2 blue-loop fraction = −n²/4+O(n log n) conditional on blue. The present result is a genuinely different, **unconditioned** measure with a sharp even-order exponent, plus a strict converse-transport bound. No claim about the unresolved exact black-loop count or Chan–Pak.

Let P be the unordered path edges of the directed frame 0→1→…→n−1. T is uniform on the 2^m framed tournaments, m=binom(n,2)−(n−1). Let T^D reverse exactly pairs in D. The antipodal partner is T^(E−P); its converse is T^P. A merged loop exists iff some permutation carries T to one of those two boards.

## 1. General signed orbit counting
For a fixed permutation σ, the equations on pairs, written using directed comparison bits, are
`b(σx,σy)=b(x,y) XOR 1[{σx,σy} in D]`.
Each unordered pair orbit contributes at most one free bit, with a consistency equation at closure (including whether endpoints swap), and path directions may fix that bit. If o(σ) counts unordered pair orbits, at most 2^o tournaments satisfy the equations, before path conditioning. Conditioning on the fixed path costs at most 2^(n−1). A union over all n! permutations costs 2^O(n log n).

For direct transport D=E−P, any two fixed vertices must be adjacent in P, since otherwise the pair is changed despite both endpoints fixed. Thus there are at most two fixed vertices; fixed unordered pairs arise only from those or from transpositions. At most n/2+1 fixed pairs, all other pair orbits have size≥2. Hence o(σ)≤n²/4+O(n), giving
`Pr(direct return) ≤ 2^(−n²/4+O(n log n))`.

## 2. Strictly smaller converse branch
Now D=P. Let f,t,s denote numbers of fixed vertices, transposition cycles, and cycles of length≥3, respectively, and l=sum lengths of the last type. Thus n=f+2t+l, l≥3s. Each transposition's named two vertices must be a path edge, as swapping its endpoints requires a bit flip. For two distinct vertex cycles, any orbit of unordered pairs between them returns without swapping endpoints, hence contains an even number of path edges. The quotient of the path by vertex cycles is connected, requiring at least f+t+s−1 distinct cross-cycle adjacencies, each carrying ≥2 path edges. Together with the t compulsory internal edges this gives
`2f+3t+2s≤n+1`.

Count pair orbits: fixed-fixed ≤f²/2; fixed-transpositions ft; fixed-long fs; within/between transpositions t²; transposition-long ≤2ts (gcd); all long-long ≤ls/2 (within a cycle of length d, floor(d/2); between lengths d,e, gcd(d,e)≤(d+e)/2). Thus
`o≤ f²/2+ft+fs+t²+2ts+ls/2`.
Set a=(f+t)/n, u=t/n, v=s/n. The right side divided by n² is
`Q=[a²+u²+v(1+a+u)]/2`.
We have 0≤u≤a and v≤min((1−a−u)/3,(1−2a−u)/2+1/(2n)). Replacing the second upper bound by its version without 1/(2n) incurs O(1/n) in Q. To maximize, split at 4a+u=1.
* If 4a+u≤1, Q≤1/6+(a²−au+u²)/3≤1/6+1/48=3/16, since u≤a≤1/4.
* If 4a+u≥1, Q≤(1−a−3au+u²)/4. If a≥1/4 this is ≤3/16 since 3au−u²≥0. Otherwise a≥1/5 (using u≤a), and 3au−u²≥2au≥u/4, so a+3au−u²≥a+u/4≥1/4. Again Q≤3/16.

Therefore o≤3n²/16+O(n). It follows that
`Pr(converse-path return) ≤ 2^(−5n²/16+O(n log n))`.
This is an upper bound, not a claimed sharp exponent for this branch. In particular a direct-return family with substantially larger mass cannot be mostly blue, since on a self-converse tournament the two transport conditions are equivalent.

## 3. Exact even-order construction attaining the direct exponent
For n=2k+4, k≥1, arrange the named frame as
`A, U_1,...,U_k, B, C, V_1,...,V_k, D`.
Let σ=(B A C D) and swap U_i with V_i for each i. Take the off-path flip D=E−P (here D used as edge-set in the formula, while the final vertex D is just a name). There are k²+2k+2 unordered-pair orbits: k² from pairs within/between the k transpositions, 2k between the 4-cycle and those transpositions, two within the 4-cycle.

The equations are consistent and frame directions compatible:
* Paired U,V intervals have the same direction along the path. A swapped U_i,V_i comparison is off-path and reverses exactly once. Across two transpositions, comparable within-interval path edges occur twice in the same orbit, or no path edge occurs.
* At the left endpoints the cross edges A→U_1 and C→V_1 are one orbit; σ takes the former to the latter in one step. At the right endpoints U_k→B and V_k→D are another orbit; σ takes the first to the second in three steps, with two intervening flipped comparisons. Remaining cross orbits contain no path edge. The two marked cross orbits remain distinct even for k=1.
* The central B→C lies on the diametric 4-cycle orbit, which swaps endpoints after two steps; its other pair A,D is off-path. The adjacent-pair orbit contains no path edge and has even length 4.
Exactly k+2 pair orbits are forced by the path: k−1 within the intervals, two cross, one central. Hence exactly 2^(k²+k) distinct framed tournaments satisfy this particular σ. Since m=2k²+5k+3,
`Pr(this named direct transport)=2^(−k²−4k−3)`.
In conjunction with §1 this proves log2 Pr(merged loop)=−n²/4+O(n log n) along all even n≥6, without typical rigidity or class enumeration. Most of the constructed family are black in the large-order sense: the total converse-return count divided by the size of this family is at most 2^(−n²/16+O(n log n)), tending to zero, and blue implies converse return when it has a direct return. This is not the blue-conditioned rate; do not equate the two probability spaces.

## 4. Exact replay
The following standalone JS checks all pair orbits, consistency and exact count through n=84 (40 boards of symbolic equations); no claim of enumerating all framed tournaments:
```js
for(let k=1;k<=40;k++){
 let n=2*k+4,A=0,B=k+1,C=k+2,D=n-1,s=Array(n);
 s[B]=A;s[A]=C;s[C]=D;s[D]=B;
 for(let i=1;i<=k;i++){s[i]=i+k+2;s[i+k+2]=i;}
 let seen=new Set(),free=0,orb=0;
 const key=(i,j)=>i<j?i*n+j:j*n+i;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(seen.has(key(i,j)))continue;
  orb++;let x=i,y=j,b=0,forced=[];
  do{
   seen.add(key(x,y));
   if(Math.abs(x-y)===1)forced.push(b^(x>y?1:0));
   let a=s[x],z=s[y];b^=Math.abs(a-z)!==1?1:0;x=a;y=z;
  }while(key(x,y)!==key(i,j));
  if((b^(x>y?1:0))!==0||new Set(forced).size>1)throw Error("inconsistent");
  if(!forced.length)free++;
 }
 if(orb!==k*k+2*k+2||free!==k*k+k)throw Error("count");
}
```

## 5. Three archive roots
* [April S28 complement anatomy](https://github.com/eliottcassidy2000/math/commit/6438efc9c9c44982bd97ab3d965913acc2be716e) separates path-fixed complement, grid reflection and physical tournament converse; equal H has many nonloops. Our two branches retain those separate operations.
* [July S159 signed tournament involution](https://github.com/eliottcassidy2000/math/commit/a6ad57d06af24d42df89ef89c4659ca8135e596b) obtains Burnside even-cycle vanishing via comparison-orbit signs. Here swapping endpoints is not forbidden outright: a named path/off-path defect can pay the required parity, giving precise orbit budgets.
* [Path-complement and deletion rerooting](https://github.com/eliottcassidy2000/math/commit/35c5dbac883f6ea24a96500bf2b1f5abb51774b8): at four vertices literal complement has three links and one loop with degree-five incidence; induced named deletion gives K2,3 on the strong fibre. Our distinct named transport preserves a two-interval order while moving four boundary sites; it is not a quotient-class adjacency or a rerooting operation.

Fermat S5994's unconditional blue XOR proof inspired replacing its degree-four graph bound by exact permutation orbit counting; inherited terrace classification already settles the stronger blue-conditioned exponent. The transfer to black/blue-unconditioned carrier gives a matching lower construction and the new separate converse gate. Next: odd-order direct lower constructions; sharp converse-branch exponent and finite actual class incidences.
