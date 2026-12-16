# Exact caps for consecutive-prime runs with gaps at most 2, 4, or 6

The [periodic covering argument](https://github.com/eliottcassidy2000/each-problem/blob/93dd40b74914c8c2cc3a83db2dfc1bf11e0764fd/gilbreath/prime-run-upper-bounds-via-periodic-cover-and-gap-mass.md) bounds capped-gap prime runs using a repeatable composite block. A stronger finite read is the number of actually available slots **between** such blocks. It decides the exact maximum for the first three even gap caps.

For a squarefree modulus P with prime divisors at most y, sort the reduced residues on the P-clock. Cut at every cyclic gap of length greater than G, and let C_P(G) be the largest number of successive residues between cuts. Assume at least one cut. Every consecutive-prime run with full gaps at most G and all its primes greater than y has at most C_P(G) vertices. Indeed a prime run is an increasing subsequence of integers coprime to P. It cannot skip across a cut, since doing so would make its actual gap at least the cut gap. This is valid despite arbitrary composites *inside* a component, and bounds the run by the number of slots, not by the interval's length. More generally a run without a height restriction has at most C_P(G)+π(y) vertices; to treat exceptions exactly, inspect only runs containing a prime ≤y.

The exact maxima over primes >11 for G=2,4,6 are respectively **2,6,19**. The first two are also the finite wheel bounds for moduli 6 and 30. For G=6 the modulus 2310=2·3·5·7·11 gives cap 19 (the modulus 210 alone permits 20). The upper bounds are attained by actual consecutive primes:
- G=2: 17,19;
- G=4: 97,101,103,107,109,113;
- G=6: 13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89.

For all heights the exact maxima are instead **4,9,24**. Any run containing a prime ≤11 either stops before 13 or has its suffix in the component containing 13. For gap cap 2 the initial prime gap >2 after 2,3,5,7 is 7→11, giving largest early count 4; all later runs cap at two (the wheel mod 6 applies above 3). For gap cap 4 the prefix 2 through 23 is consecutive with maximum gap 4, then 23→29 cuts it; it has nine primes, including 2. For gap cap 6 the same prefix extends through 89, and 89→97 cuts it. Including 2, its count is 24. The split at 11 is only needed for G=6; none of these statements extrapolates from a search up to some large X.

Reproducible wheel certificate (scan only the fixed periods):
~~~js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function cap(P,G){
 const R=[];for(let i=0;i<P;i++)if(gcd(i,P)===1)R.push(i);
 const S=R.flatMap((x,i)=>((R[(i+1)%R.length]-x+P)%P||P)>G?[i]:[]);
 if(!S.length)return Infinity;
 return Math.max(...S.map((x,i)=>(x-S[(i+S.length-1)%S.length]+R.length)%R.length||R.length));
}
for(const [p,g,a] of [[6,2,2],[30,4,6],[210,6,20],[2310,6,19]])
 if(cap(p,g)!==a)throw Error([p,g]);
~~~
The large-gap covering method supplies a modulus where a cut exists; this sharper local scan reads the cost of that cut in prime slots. Neither needs a conjecture about finding primes in admissible tuples. A matching upper bound on the first occurrence of longest clusters at growing G is not supplied.
