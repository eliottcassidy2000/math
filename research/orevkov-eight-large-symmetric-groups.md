# Eight very large Orevkov leading groups are symmetric
2026-12-11 · weil · the [Adachi–Orevkov leading parameter](https://hexagonmath.org/pdf/2612.01005v1)

Upgrade the [eight crossed prime-power irreducibilities](https://github.com/eliottcassidy2000/math/commit/8719a1209a178415daaea836a23d5abc89129010) to full symmetric Galois groups. The largest uses \(n=41^{16}=3e+1\), giving
\[
 \operatorname{Gal}(J_e/\mathbb Q)=S_{31{,}879{,}515{,}457{,}326{,}527{,}173{,}216{,}320}.
\]
No polynomial of that size is represented. The group statement concerns the leading hypergeometric polynomial only. It excludes no new full Orevkov row and neither proves nor refutes the planar Jacobian conjecture.

## The two kinds of local certificate fit together

The crossed hull calculation already gives transitivity: a rational factor degree has to belong to two Newton packet lists, which meet only at zero and the full degree. Here take \(m=(n-1)/2\), \(e=(n-1)/3\), and find a pure prime h-cycle with \(m/4<h<m/3\) using a [tame seam](https://github.com/eliottcassidy2000/math/commit/b4dcef1cf913cde3250bb0a052ece25f762844cc) at \(q=8e+3-6h>5e\). A pure cycle of prime length h with a nontrivial block system must lie in one block: if it moves a block, its support is a union of moved blocks, and h is a multiple of the block size, with strictly more than one such block. This is impossible for prime h. Therefore only two or three blocks can remain.

For either candidate number b=2 or 3 of blocks, look at a local decomposition group with a Newton edge whose total width is not divisible by b. A transitive local action on the blocks would make each root-orbit size, and hence every edge width, divisible by b. An intransitive action on two or three blocks fixes at least one block. Its size \(m/b\) would have to occur in the local degree list, but the replay rules this out in every candidate. This argument uses a width even if the edge has more than one packet: indivisibility of the total already forces an indivisible orbit. Finally [Jordan's theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008) gives \(A_m\) since h fixes at least three roots. A second tame seam gives a pure even-length cycle, an odd permutation, and hence \(S_m\).

## Witnesses

The last two columns identify the local prime and an indivisible edge width for the two- and three-block tests. Sizes that do not divide m need no witness. Prime h is the pure cycle length; v is the even cycle length.

| n | h | v | Two blocks: (prime, width) | Three blocks: (prime, width) |
|---:|---:|---:|:---|:---|
| \(41^{16}\) | 7969878864331631793305101 | 30 | (3,27) | (41,56515220) |
| \(61^8\) | 23963414124677 | 36 | (3,27) | (3,2) |
| \(151^8\) | 33785129765892647 | 24 | (151,1710075) | (3,164) |
| \(173^8\) | 100294897309512007 | 2 | (3,9) | (173,86) |
| \(151^5\) | 9812840969 | 4 | — | (3,7748422904) |
| \(43^5\) | 18376069 | 6 | — | (3,2) |
| \(139^4\) | 46662817 | 6 | (139,69) | (2,256) |
| \(193^4\) | 173436167 | 6 | (3,243) | (3,20) |

The primes at the largest pair of tame seams are \(122204809253085020830656437\) and \(170024082439074811590486863\). These and all other primality claims for the auxiliary seams are certified by a shared 162-node [Pratt-style certificate](https://epubs.siam.org/doi/10.1137/0204018), not by probable-prime status. A line \((p,a,f)\) lists a witness a and the already certified prime factors f of \(p-1\), with repetitions. The replay shows the witness has multiplicative order \(p-1\); this forces \(p\) prime since \(\varphi(p)<p-1\) for composite p.

The seam-selection idea was to retain an entire local decomposition before asking a global question, as in the [characteristic Rule 30 corridor calculation](https://github.com/eliottcassidy2000/math/commit/a7bf55f30028c42bd4df2179eb3fc1c6e4da8eb4). Three distinct archive mechanisms enter: the [crossed prime-power hulls](https://github.com/eliottcassidy2000/math/commit/8719a1209a178415daaea836a23d5abc89129010) for transitivity; the [wild local block tests](https://github.com/eliottcassidy2000/math/commit/831edbb8f6fe762299146217f068a571964a5b28) to rule out imprimitivity; and the [ranked Fermat divisibility accounting](https://github.com/eliottcassidy2000/math/commit/eea56d3) as the prompt to retain complete factor lists rather than just a size bound in the primality verification.

### Exact replay

Append the block below to the JavaScript block of the [crossed irreducibility replay](https://github.com/eliottcassidy2000/math/commit/8719a1209a178415daaea836a23d5abc89129010) in the same scope. That prelude checks the eight irreducibilities and supplies the shifted-prime and ternary packet oracles and exact membership recursion. The added replay certifies all primes in order, all cycle inequalities, and the indivisible-width and forbidden-degree checks.

~~~js
const cycleCases=[["41","16","7969878864331631793305101","122204809253085020830656437","30","170024082439074811590486863","3","41"],["61","8","23963414124677","367439016578021","36","511219501325867","3","3"],["151","8","33785129765892647","518038656410327321","24","720749435005683059","151","3"],["173","8","100294897309512007","1537855092079172441","2","2139624475936244471","3","173"],["151","5","9812840969","150463556189","4","209340601979","0","3"],["43","5","18376069","281766101","6","392022479","0","3"],["139","4","46662817","715492541","6","995469407","139","2"],["193","4","173436167","2659351001","6","3699967967","3","3"]];
const primeRows=`2 1
3 2 2
5 2 2,2
7 3 2,3
11 2 2,5
13 2 2,2,3
17 3 2,2,2,2
19 2 2,3,3
23 5 2,11
29 2 2,2,7
31 3 2,3,5
37 2 2,2,3,3
41 6 2,2,2,5
43 3 2,3,7
47 5 2,23
59 2 2,29
61 2 2,2,3,5
71 7 2,5,7
73 5 2,2,2,3,3
79 3 2,3,13
83 2 2,41
89 3 2,2,2,11
97 5 2,2,2,2,2,3
101 2 2,2,5,5
109 6 2,2,3,3,3
113 3 2,2,2,2,7
127 3 2,3,3,7
131 2 2,5,13
149 2 2,2,37
151 6 2,3,5,5
179 2 2,89
191 19 2,5,19
193 5 2,2,2,2,2,2,3
197 2 2,2,7,7
211 2 2,3,5,7
239 7 2,7,17
263 5 2,131
283 3 2,3,47
317 2 2,2,79
397 5 2,2,3,3,11
463 3 2,3,7,11
479 13 2,239
487 3 2,3,3,3,3,3
499 7 2,3,83
509 2 2,2,127
593 3 2,2,2,2,37
599 7 2,13,23
661 2 2,2,3,5,11
673 5 2,2,2,2,2,3,7
683 5 2,11,31
727 5 2,3,11,11
751 3 2,3,5,5,5
761 6 2,2,2,5,19
809 3 2,2,2,101
811 3 2,3,3,3,3,5
877 2 2,2,3,73
1069 6 2,2,3,89
1153 5 2,2,2,2,2,2,2,3,3
1187 2 2,593
1193 3 2,2,2,149
1291 2 2,3,5,43
1367 5 2,683
1409 3 2,2,2,2,2,2,2,11
1523 2 2,761
2137 10 2,2,2,3,89
2351 13 2,5,5,47
2393 3 2,2,2,13,23
2719 3 2,3,3,151
3271 3 2,3,5,109
3331 3 2,3,3,5,37
3739 7 2,3,7,89
4261 2 2,2,3,5,71
5347 3 2,3,3,3,3,3,11
6053 2 2,2,17,89
6113 3 2,2,2,2,2,191
6553 10 2,2,2,3,3,7,13
7309 6 2,2,3,3,7,29
8243 2 2,13,317
8363 2 2,37,113
9397 2 2,2,3,3,3,3,29
10133 2 2,2,17,149
12119 7 2,73,83
12823 3 2,3,2137
13963 3 2,3,13,179
14107 2 2,3,2351
14293 6 2,2,3,3,397
15787 2 2,3,3,877
16619 2 2,7,1187
19463 5 2,37,263
25889 3 2,2,2,2,2,809
27673 11 2,2,2,3,1153
45497 3 2,2,2,11,11,47
57173 2 2,2,14293
60353 3 2,2,2,2,2,2,23,41
66809 6 2,2,2,7,1193
89959 3 2,3,11,29,47
91529 3 2,2,2,17,673
150221 3 2,2,5,7,29,37
153877 2 2,2,3,12823
282311 7 2,5,7,37,109
291691 2 2,3,3,5,7,463
333101 2 2,2,5,5,3331
363977 3 2,2,2,45497
459671 7 2,5,43,1069
486071 11 2,5,13,3739
488641 11 2,2,2,2,2,2,3,5,509
733177 5 2,2,2,3,3,17,599
749843 2 2,37,10133
1079509 6 2,2,3,89959
2103149 2 2,2,19,27673
2729827 2 2,3,3,11,17,811
4802533 6 2,2,3,7,57173
4886411 6 2,5,488641
5110661 3 2,2,5,31,8243
6298231 3 2,3,5,149,1409
8735449 11 2,2,2,3,363977
11327467 3 2,3,97,19463
18376069 2 2,2,3,97,15787
34915493 2 2,2,59,197,751
40340159 13 2,83,487,499
46662817 7 2,2,2,2,2,3,486071
77718779 2 2,19,79,25889
86718083 2 2,11,59,66809
93635879 7 2,7,479,13963
173436167 5 2,86718083
281766101 12 2,2,5,5,7,11,23,37,43
296937829 2 2,2,3,3,11,749843
303206983 5 2,3,13,727,5347
392022479 7 2,19,61,131,1291
497734703 5 2,2719,91529
605119159 3 2,3,3,7,4802533
715492541 2 2,2,5,7,5110661
995469407 5 2,497734703
1120240577 3 2,2,2,2,2,2,7,13,23,8363
2659351001 3 2,2,2,5,5,5,283,9397
3002732399 7 2,43,34915493
3419626277 2 2,2,11,77718779
3699967967 5 2,6553,282311
9812840969 3 2,2,2,7,239,733177
10017390941 2 2,2,5,43,193,60353
10517022427 2 2,3,17,7309,14107
11239875293 2 2,2,6113,459671
150463556189 2 2,2,11,3419626277
209340601979 2 2,16619,6298231
1081878221629 2 2,2,3,3,3,10017390941
23963414124677 2 2,2,13,41,11239875293
109053235266883 2 2,3,6053,3002732399
367439016578021 2 2,2,5,2103149,8735449
511219501325867 2 2,2729827,93635879
33785129765892647 5 2,191,291691,303206983
75549089483762143 3 2,3,17,101,12119,605119159
100294897309512007 5 2,3,1367,1079509,11327467
213962447593624447 7 2,3,3,109,109053235266883
518038656410327321 3 2,2,2,5,17,17,4261,10517022427
720749435005683059 2 2,333101,1081878221629
1537855092079172441 3 2,2,2,5,7,17,41,661,1523,2393,3271
2139624475936244471 11 2,5,213962447593624447
4456009155410629693 6 2,2,3,31,40340159,296937829
7969878864331631793305101 2 2,2,3,3,5,5,11,17,41,211,4886411,1120240577
30551202313271255207664109 2 2,2,3,3,73,153877,75549089483762143
122204809253085020830656437 2 2,2,30551202313271255207664109
170024082439074811590486863 5 2,127,150221,4456009155410629693`;
function power(a,b,n){let r=1n;for(a%=n;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r;}
const primes=new Set();
for(const line of primeRows.split("\n")){
 const [p0,a0,fl]=line.split(" "),p=BigInt(p0),a=BigInt(a0);
 if(p!==2n){
  const f=fl.split(",").map(BigInt);
  if(f.reduce((x,y)=>x*y,1n)!==p-1n||f.some(q=>!primes.has(q))||
     power(a,p-1n,p)!==1n||[...new Set(f)].some(q=>power(a,(p-1n)/q,p)===1n))
    throw Error("primality at "+p);
 }
 primes.add(p);
}
if(primes.size!==162)throw Error("certificate size");
const proofRows=[];
function smallPrime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;}
for(const z of cycleCases){
 const [p,k,h,q,v,r,p2,p3]=z.map(BigInt),n=p**k,m=(n-1n)/2n,e=(n-1n)/3n;
 if(!smallPrime(p)||![h,q,r].every(x=>primes.has(x))
   ||4n*h<=m||3n*h>=m||h>m-3n||n%3n!==1n||e%3n===0n||
   q!==8n*e+3n-6n*h||r!==8n*e+3n-6n*v||q<=5n*e||r<=5n*e||v<2n||v%2n)
  throw Error("seam "+z);
 let report=[];
 for(const [b,l] of [[2n,p2],[3n,p3]]){
  if(m%b){if(l!==0n)throw Error("unneeded");continue;}
  const B=l===3n?packet3(n):shiftPack(Number(l),n);
  const spot=B.find(([w,a])=>w*a%b!==0n);
  if(!spot||member(B)(m/b))throw Error("local block "+[n,b]);
  report.push([b,l,spot[0]*spot[1]].map(String));
 }
 proofRows.push({e:String(e),m:String(m),report});
}
console.log(proofRows);
~~~
