# Local Cramér-cap foil with wheel 7: a six-step control, longer actual restoration

2026-12-22. Direct response to Neményi's wheel-5 nine-step witness (commit 9862a08982812c96b6fc4de7144f6ff418a69001). **Exact finite counterfeit**, not an actual-prime failure or a growing-wheel result.

Keep the actual prime prefix 2,3,5,7,11 (rank convention p_0=3 for the half-gap tape). After p_3=11 choose
```
13,17,23,31,41,43.
```
The half-gap apex at rank 9 is 2; the leading full prime-2 wall first fails at depth **10**, value 3. A cap-constrained endpoint search restores the genuine tape at p_375=2591. Thereafter and before the graft every prime is the original one. The longest restoration search in the earlier wheel-7 tests stopped at 200 ranks; extending the physical horizon is essential for this particular receipt.

* Every modified rank retains the original indexed residue mod 4.
* Every inserted label passes wheel 7 (2,3,5,7).
* All gaps from left endpoint >=11 obey the LOCAL bound log²(x), and every full gap <=154.
* The actual million-gap endpoint 16,290,089 is unchanged; exact global maximum full gap is still 154 (three actual occurrences outside the graft).
* 369 of its 372 replaced values differ from the actual tape. Largest changed-gap ratio to log²(x) is 10/log²(31)≈0.848014, far inside the cap.

The search used the actual full half-gap right diagonal as a state, not a parity or maximum-height projection. After a bad feed, literal per-rank endpoint sets retain all cap-compatible successors and backpointers; choose the first actual endpoint reached. This checks the physical restoration rather than assuming a continuous corridor.

## Exact replay

The literal receipt is provided below. The rational log lower bound is the positive partial series for log((1+z)/(1-z)) at the range-reduced argument, rounded down. Verify the entire changed window; independently sieve and verify the actual exterior through the point where the rational log-square bound exceeds 154, then the global cap proves the rest. No numerical tolerance in verification.

```js
const receipt={"j":3,"k":9,"end":375,"w":[13,17,23,31,41,43,53,61,67,71,73,79,89,103,107,109,127,131,137,149,157,163,167,169,173,179,187,193,199,209,211,221,223,227,229,239,241,247,253,257,263,271,283,299,313,317,319,337,347,349,359,361,367,373,377,379,389,391,403,409,421,431,433,439,449,457,463,467,473,479,487,493,509,517,521,523,529,547,557,559,563,569,577,589,599,607,611,619,631,643,647,649,653,659,661,667,673,683,689,691,697,703,709,719,733,739,757,761,767,779,781,787,799,809,811,817,821,829,839,851,853,857,859,863,869,871,883,887,893,901,913,929,943,949,953,967,977,979,983,989,991,997,1009,1019,1027,1033,1037,1039,1051,1063,1067,1079,1081,1093,1097,1103,1109,1111,1123,1129,1139,1147,1153,1157,1177,1187,1189,1199,1201,1207,1213,1219,1229,1231,1237,1243,1247,1249,1261,1271,1273,1277,1279,1289,1291,1297,1303,1307,1313,1319,1321,1333,1349,1357,1363,1369,1387,1397,1409,1411,1417,1423,1427,1429,1439,1441,1453,1459,1471,1483,1489,1499,1501,1507,1513,1517,1523,1529,1531,1543,1549,1553,1559,1567,1571,1573,1579,1583,1597,1607,1619,1621,1633,1639,1643,1651,1663,1667,1669,1681,1691,1699,1703,1711,1723,1733,1741,1747,1753,1769,1783,1789,1807,1817,1829,1831,1843,1849,1853,1861,1867,1873,1877,1879,1889,1901,1903,1909,1919,1921,1927,1931,1933,1937,1943,1951,1963,1979,1993,1999,2003,2017,2021,2027,2029,2033,2039,2041,2047,2053,2057,2059,2069,2071,2083,2089,2101,2111,2119,2123,2129,2131,2137,2143,2153,2159,2161,2173,2179,2183,2189,2203,2207,2209,2213,2227,2237,2249,2251,2257,2269,2279,2287,2291,2293,2297,2309,2311,2323,2327,2339,2341,2353,2357,2363,2369,2377,2381,2383,2389,2399,2413,2419,2423,2437,2447,2449,2453,2459,2461,2473,2479,2483,2489,2491,2497,2501,2503,2507,2519,2521,2533,2539,2549,2551,2563,2567,2573,2579,2581,2587,2591]};
const lim=16500000,F=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!F[i])for(let j=i*i;j<=lim;j+=i)F[j]=1;
for(let i=3;i<=lim;i+=2)if(!F[i])p.push(i);
const Q=1000000000n;
function al(a,b){let o=0n,aa=a,bb=b;for(let j=0;j<8;j++){
 o+=2n*Q*aa/(BigInt(2*j+1)*bb);aa*=a*a;bb*=b*b;}return o}
const l2=al(1n,3n);
function ll(x){let k=31-Math.clz32(x),b=1n<<BigInt(k);return BigInt(k)*l2+al(BigInt(x)-b,BigInt(x)+b);}
let prev=p[receipt.j],changes=0;
if(receipt.w.length!==receipt.end-receipt.j||receipt.w.at(-1)!==p[receipt.end])throw Error("anchor");
for(let i=0;i<receipt.w.length;i++){
 let x=receipt.w[i],g=x-prev,l=ll(prev);
 if(g<=0||g>154||BigInt(g)*Q*Q>l*l||[2,3,5,7].some(q=>x%q===0)||x%4!==p[receipt.j+1+i]%4)throw Error("physical");
 if(x!==p[receipt.j+1+i])changes++;
 prev=x;
}
let a=[2,...p.slice(0,receipt.j+1),...receipt.w],first=0,depth=0,apex;
while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));depth++;if(!first&&a[0]!==1){first=depth;apex=a[0]}}
if(first!==10||apex!==3||changes!==369)throw Error("wall");
let max=0,checked=0,cut=0,still=0;
for(let j=1;j<=1048576;j++){
 let g=p[j]-p[j-1];max=Math.max(max,g);
 if(g===154&&!(j>receipt.j&&j<=receipt.end))still++;
 if(p[j-1]>=11&&!cut){let l=ll(p[j-1]);if(BigInt(g)*Q*Q>l*l)throw Error("exterior cap");checked++;if(l*l>=154n*Q*Q)cut=p[j-1]}
}
if(max!==154||still!==3||checked!==21641||cut!==245171||p[1048576]!==16290089)throw Error("exterior");
console.log({first,apex,changes,max,still,checked,cut,endpoint:p[1048576]});
```

## Three freshly read archive routes
* [Terminal coalescence by one late residue read](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-one-late-residue-read-terminal-coalescence.md): exact equality with the named physical continuation is stronger than a surviving projection. The graft restores the entire prime tape from its actual endpoint, even though its earlier leading failure remains.
* [Disjoint odd-palette staircases](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_disjoint_staircase_odd_palette_obstructions_20261213.md): a shared top dependency interval prevents counting overlapping counterexamples as independent tests. No extra disjoint-packing claim here.
* [Adjacent-control exact reset length](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-gilbreath-adjacent-alphabet-reset-length.md): a local control word and the delay needed to merge its effect differ; the six-step failure is cheap in control length but restoration occupies a longer physical interval.

Next target is stronger wheel/modulus data and a growing-prefix local-cap foil. This example by itself gives only a finite failure of sufficiency for the stated coarse data.
