# No nontrivial positive periodic Collatz source through 80 DFAO states: a grouped residue-height sieve

2026-12-22. Extend the earlier exact periodic-state censuses of the autonomous project with a **state-budget theorem**, without enumerating any automata at the new ranks. Use the published [Barina convergence verification up to 2^71](https://link.springer.com/article/10.1007/s11227-025-07337-0), also recorded in his [verification project](https://pcbarina.fit.vutbr.cz/). Conditional only on that established computational verification, every positive integer with an eventually periodic normalized MSB-first binary DFAO parity tape using at most **80 states** reaches the 1↔2 cycle. This does not address nonperiodic automatic sources or enumerate all positive periodic seeds at these large budgets.

## 1. State period and cycle budget
For the shortcut T, identical future parity blocks of length k imply the corresponding integer starts are congruent modulo 2^k (their difference is multiplied by an odd power of 3 and divided by 2 on each step). Thus identical infinite future parity implies equal positive integer starts. Consequently the least eventual parity period is exactly the minimal cycle length r.

For a normalized m-state binary DFAO with eventually periodic tape of minimal period r=2^e d, d odd, the period budget is e+d≤m, as in Riemann's suffix-equivalence proof: define R_k by equal outputs after every suffix of length ≥k. R_k coarsens monotonically, and equality in consecutive layers implies permanent stabilization since the next relation is the pullback of the current relation under the two digit maps. On the tail, states at sufficiently large prefix addresses of distinct residues mod d cannot belong to the limiting equivalence (large suffix blocks contain full periods, and displacement of the two blocks is not divisible by d). Thus at least d limiting classes. Stabilization by m−d forces 2^(m−d)d to be an eventual period via prefixes u,u+d, so e≤m−d.

If a nontrivial cycle has o odd steps, each odd cycle value x satisfies x≥B=2^71 by Barina's result; these o values are distinct and none is divisible by 3. Indeed a multiple of 3 on a cycle could only have an even predecessor, hence all predecessors would be divisible by3 and all steps even, impossible. The exact logarithmic identity is
    Δ=r log 2−o log 3=Σ_(odd x) log(1+1/(3x)) >0.
In particular r/(log₂(3+1/B))≤o<r/log₂3. All candidate periods can be enumerated with e+d≤80, not on the scale of 2^79. At a fixed r the upper bound on o makes Δ smaller and the reciprocal budget larger, so it suffices to test the largest INTEGER possibility with a safe outward rational log interval. This test alone excludes all states ≤70; at 71 it leaves r=2^70, o=744870380327763858305.

## 2. Charging the actual minimum to every prefix of a parity word
If an odd cycle value x has a prefix of j shortcut steps with o_j odds, its actual image is (3^o_j x+c_j)/2^j, where 0≤c_j≤3^j−2^j (induction from the two affine recurrence updates). This image is still in the same cycle and is >=B. Hence
    x≥B·2^j/3^o_j−3^k, j≤k.
For a length-k parity word beginning with an odd step, let Mword=max_{0≤j≤k} (2^j/3^o_j). The necessary threshold is
    x≥Hword=max(B,ceil(B·Mword)−3^k).
There is one exact residue modulo 2^k for each length-k parity word: inductively the lift choosing the next bit swaps the parity after the prior steps. Since the first bit is odd there are 2^(k−1) such residues. Combine with the nonmultiple-of-3 condition, giving two residue lanes modulo M=3·2^k per word.

We need not enumerate 2^39 words at k=40. The dynamic program groups words by (actual number of odds, j*,o_j* of the maximizing prefix). Update the current odd count by 0 or1 and compare 2^j 3^o* with 2^j* 3^o_j using integer powers; retain maximum marks and multiplicities. Finally aggregate by threshold Hword. The exact k=40 computation has just 2616 dynamic terminal marks and 498 threshold groups, with total lane multiplicity 2^40=1,099,511,627,776. The congruence lanes have different offsets, which we bound conservatively rather than assume uniform independence.

## 3. Rigorous harmonic budget of distinct cycle odds
For each threshold H and lane step M, its first permitted integer in the enlarged set lies in [H,H+M−1]. If the cutoff X≥H, there are at least floor((X−H+1)/M) and at most floor((X−H)/M)+1 such numbers ≤X, regardless of offset. (Here the enlarged set imposes only the threshold and parity residue, so it contains all actual odd cycle candidates.) Choose X by exact binary search so the summed lower count is ≥o. The largest possible reciprocal sum over o distinct actual odd cycle values is bounded by the sum over all enlarged permitted values up to X, since the reciprocal is positive decreasing and this enlarged prefix contains at least o points. For each group with multiplicity w and n=floor((X−H)/M)+1, bound from above by pretending the first term in every lane is H, ignoring disjoint offsets:
    Σ_{j=0}^{n−1} 1/[3(H+jM)] ≤ (1/(3M)) log[(2H+(2n−1)M)/(2H−M)].
This follows by integrating 1/t over the symmetric width-M intervals around each term, since 1/t is convex. H≥B≫M ensures positivity. Multiply by w and sum. This gives an explicit upper bound U(r,o) on Δ for the actual cycle, without any statistical approximation or assumption of independent parity patterns.

## 4. The exact finite exclusion
Use 300-bit fixed-point atanh-series lower and upper bounds on log2, log3 and all the integral logarithms. Initial candidate selection uses log(3+1/B)≤log3+1/(3B). For harmonic terms normalize their rational argument by a power of two and round upwards before enclosing its atanh expansion; exact integer ceilings throughout. Enumerate d odd, e≥0 by l=e+d. First basic candidate appears at l=71. A simple two-step residue sieve already excludes l≤76, an 8-step lane sieve excludes l≤79, and the 40-step **grouped** sieve excludes every candidate l≤80. The first still-admissible period from this particular bound is l=81,d=3,e=78; no existence assertion.

The 40-step replay through the first remaining frontier tests 1681 (d,e) pairs and 36 basic candidate integer intervals, all intervals up to l=80 rejected. For example:
- l=71,d=1,e=70: lower Δ≈0.0672529, grouped upper U is much smaller.
- l=80,d=1,e=79: lower Δ≈0.3765045, grouped upper well below it.
- l=80,d=9,e=71: lower Δ≈0.1119399, grouped upper≈0.0610272.
- l=81,d=3,e=78: still-admissible maximal odd count 572060452091722643178287, Δ lower≈0.0154505 vs U≈0.2148421.
All comparisons in the replay are integers, not these displayed decimal approximations. In particular there is no claim of infeasibility beyond 80 states.

## Replay
```js
const sc=1n<<300n;
function logs(a,b,N=180){
 let l=0n,u=0n,x=a,y=b;
 for(let k=0;k<N;k++){let den=BigInt(2*k+1)*y,num=2n*sc*x;l+=num/den;u+=(num+den-1n)/den;x*=a*a;y*=b*b}
 let num=2n*sc*x*b*b,den=BigInt(2*N+1)*y*(b*b-a*a);u+=(num+den-1n)/den;return[l,u]
}
let [l2lo,l2hi]=logs(1n,3n),[l3lo,l3hi]=logs(1n,2n),B=2n**71n,bHi=l3hi+(sc+3n*B-1n)/(3n*B);
function logUpper(a,b){let k=0n;while(a>=2n*b){b*=2n;k++}let z=1n<<64n,hi=(a*z+b-1n)/b;return k*l2hi+logs(hi-z,hi+z,42)[1]}
function groups(k){
 let P2=Array.from({length:k+1},(_,i)=>2n**BigInt(i)),P3=Array.from({length:k+1},(_,i)=>3n**BigInt(i));
 let m=new Map([["1,0,0",1n]]);
 for(let j=2;j<=k;j++){let n=new Map;for(let [key,c] of m){let [o,a,b]=key.split(",").map(Number);
  for(let bit of [0,1]){let oo=o+bit,aa=a,bb=b;if(P2[j]*P3[b]>P2[a]*P3[oo]){aa=j;bb=oo}let z=[oo,aa,bb].join(",");n.set(z,(n.get(z)??0n)+c)}}m=n}
 let R=new Map;for(let [key,c] of m){let [o,a,b]=key.split(",").map(Number),th=(B*P2[a]+P3[b]-1n)/P3[b]-P3[k];if(th<B)th=B;let z=String(th);R.set(z,(R.get(z)??0n)+2n*c)}
 return {G:[...R].map(([x,n])=>[BigInt(x),n]),M:3n*P2[k],S:m.size};
}
function budget(o,bank){
 let {G,M}=bank,count=X=>G.reduce((s,[b,n])=>s+(X>=b?n*((X-b+1n)/M):0n),0n),lo=B,hi=B+o;
 while(count(hi)<o)hi*=2n;while(lo<hi){let m=(lo+hi)>>1n;if(count(m)>=o)hi=m;else lo=m+1n}
 let X=hi,ub=0n;for(let [x,m] of G)if(x<=X){let n=(X-x)/M+1n,lk=logUpper(2n*x+(2n*n-1n)*M,2n*x-M);ub+=m*((lk+3n*M-1n)/(3n*M))}
 return {ub,X};
}
let basic=0,rows=[],surv=[],tested=0,bank=groups(40);
for(let m=1;m<=110;m++){let found=[];for(let d=1;d<=m;d+=2){
 let e=m-d,r=BigInt(d)<<BigInt(e);tested++;
 let lo=(r*l2lo+bHi-1n)/bHi,hi=r*l2hi/l3lo;if(lo<1n)lo=1n;if(hi<lo)continue;
 basic++;let {ub,X}=budget(hi,bank),dl=r*l2lo-hi*l3hi;
 let rec={m,d,e,r:String(r),o:String(hi),deltaLo:Number(dl)/Number(sc),ub:Number(ub)/Number(sc),cnt:String(hi-lo+1n),X:String(X)};
 rows.push(rec);if(dl<=ub)found.push(rec);
 }if(found.length){surv=found;break}
}
if(surv[0].m!==81||basic!==36||tested!==1681||bank.G.length!==498||bank.S!==2616)throw Error("replay");
return {tested,basic,surv,rows};
```
Each claimed state budget is an arithmetic consequence of the finite convergence verification plus the suffix-merger theorem; not a new independent computation of 2^71 or an exhaustive DFAO source census.

## Three old bridges
- [Erdős50 nested small-prime prefix slope obstruction](https://github.com/eliottcassidy2000/math/commit/dafd1826c811b46e47a405ac84420557271315dc) localizes a global obstruction to every smaller prefix. Here every Collatz prefix charges an actual necessary height threshold before selecting the worst reciprocal bank.
- [Gilbreath late-payment prime-wall gcd fences](https://github.com/eliottcassidy2000/math/commit/e0818051fdfae9dc472b102f2a4cdb57925f6d31) turns actual local route demands into global excluded supports. Here a hypothetical cycle minimum forbids every lower prefix height, and the divisibility classes are kept individually instead of a density heuristic.
- [July LRC harmonic collapse-rate and Farey envelope](https://github.com/eliottcassidy2000/math/commit/3c8823c0e08baf9f2a1609bb84fb106d9e863bbf) separates an actual harmonic envelope from raw overlap counts. Our grouped integral upper bound is an exact monotone price for distinct odds, rather than counting each lane separately at an unrealizable common minimum.

A useful next step is to add BOTH forward and inverse necessary valuations to these threshold groups, or use the exact DFAO word structure at the remaining period 3·2^78. The present harmonic bound leaves that candidate unresolved.
