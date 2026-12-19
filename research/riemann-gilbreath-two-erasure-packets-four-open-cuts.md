# The two-erasure packet gap is down to two cuts

For the same fixed binary rejected-successor masks at each cut in the 8,192-gap Gilbreath panel, the two-flagged-erasure linear transmission optimum lies in **31,319–31,322 reports**, tightening the [31,313–31,337 census](https://github.com/eliottcassidy2000/math/blob/9fa52d2a290b7e2cdedc46585da438a6be00dfca/research/gilbreath-two-erasure-packet-census.md). Only cuts **13 and 15** remain open in this accounting; 8,190 of 8,192 are now exact. The independently verified [five-report matching test](https://github.com/eliottcassidy2000/math/blob/27d40db2a3fc03d0df10b879ee50434f10e0bcfe/research/littlewood-gilbreath-k4-k6-five-report-frontier.md) supplies the two additional lower bounds at cuts 25 and 2081. The model also separates one unflagged error per cut, with source residues and the early wheel unchanged.

Use the graph on the binary span whose edges are pairs with XOR in the rejected mask set. On any clique, the images must be distinct and have pairwise Hamming distance at least three. Unlike the subspace bound, this allows an irregular set of any cardinality. The 136-vertex clique at cut 15 has too many vertices for length ten, since (136(10+1)>2^{10}), so the lower bound there rises from 9 to 11. A five-vertex clique at each of cuts 5498 and 5843 forces six reports: a hypothetical length-five distance-three code on five words extends by parity to length six and distance at least four. The ten unordered pairs would need a total of at least 40 coordinate disagreements, but each of six coordinates can contribute at most six, totaling at most 36.

For the upper bounds, smaller clean linear banks supply 13 shorter parity-check extensions. The clean three-report bank at cut 19 comes from [Gauss's quotient-complement replay](https://github.com/eliottcassidy2000/math/blob/6b3a404063401b0fa4f7cba7fbf0bce683d15dae/research/gauss-gilbreath-linear-packets-exact-budget.md); the other rows were found by proposing linear reports and solving the last clean separation by binary elimination. Only the explicit verified banks, not heuristic failures, enter the claims.

| Cut | Old bracket | New bracket |
|---:|---:|---:|
| 13 | 7–9 | 7–9 |
| 15 | 9–13 | 11–12 |
| 19 | 6–9 | 6–6 |
| 22 | 6–7 | 6–6 |
| 25 | 5–6 | 6–6 |
| 28 | 5–6 | 5–5 |
| 155 | 6–7 | 6–6 |
| 232 | 6–7 | 6–6 |
| 1012 | 6–7 | 6–6 |
| 2081 | 5–6 | 6–6 |
| 2158 | 6–7 | 6–6 |
| 3414 | 6–7 | 6–6 |
| 5498 | 5–6 | 6–6 |
| 5843 | 5–6 | 6–6 |
| 6136 | 6–7 | 6–6 |
| 7049 | 6–7 | 6–6 |
| 7670 | 6–7 | 6–6 |
| 8083 | 6–7 | 6–6 |

The extension counts transmitted XORs, not physical addresses. It is for the fixed per-cut observer and does not give an unconditional result about prime gaps.

## Certificate replay

Append this to the [existing mask generator and census](https://github.com/eliottcassidy2000/math/blob/6a07445fbf12b68235b2bd046661eff9bb1e6f3e/04-computation/gilbreath-packets-two-erasures.js). It verifies new output distances directly and all clique edges. The rest of the census stays unchanged.

```js
{
const U={"15":["45185348","59891120","40690732","9824376","13028492","54214560","42334168","276"],"19":["262401","1233125392","9814827273"],"22":["547286408490","622113443596","16785920"],"28":["3107136144014033","68878876672"],"155":["5609668902402","299138317611434","2080"],"232":["28037286714852102012439","851785237533620236730","321"],"1012":["100551438275444573613570","1209113521766351893995690","34"],"2158":["25906399537639095831","3235009593222427066","261"],"3414":["1260231476","7702571620","324"],"6136":["1486787650374477","5725458474742772","80"],"7049":["30161628","86639965","4105"],"7670":["6230082845703164","150350419196768","84"],"8083":["74375825756","5769245860","320"]};
const C={"15":["0","989132","841472","989120","63903680","63903692","51173120","63756032","53532428","15783692","53483468","53483456","15734732","3200780","15980288","1038080","1038092","66115340","63952640","63952652","3151808","66066380","63756044","51369728","13621004","51320780","51320768","13572044","13572032","51369740","13620992","3151820","792524","66311936","53729024","3397376","13424396","51124172","13424384","13375436","54515660","66262988","3348428","63707084","792512","51124160","4184012","15931340","13375424","54515648","63707072","53680076","4184000","66262976","3348416","16766924","15931328","67098572","16766912","53680064","53729228","53729216","3397568","3397580","67098560","15980492","15980480","66312140","66312128","66901952","16570304","16570316","66901964","3987392","54319040","54319052","3987404","12834764","63166412","50583488","12834752","63166400","251852","251840","50583500","16520960","66852608","66852620","16520972","3938048","3938060","54269696","54269708","4184048","54515696","67098620","16766972","16766960","67098608","13615164","63946812","66109500","15777852","3194940","53526588","53723184","3391536","66306096","15974448","50577660","246012","12828924","63160572","246000","50577648","63160560","12828912","3342576","53674224","50528316","196668","63111228","12779580","50528304","196656","63111216","12779568","12582960","12582972","62914608","62914620","50331696","50331708","48","60","50331648"],"5498":["0","215","5592432","5592423","5592427"],"5843":["0","1476384102","1476384090","1476384170","1476384106"]};
for(const [n,pp] of Object.entries(U)){
 const b=hamming(pp.map(BigInt));
 if(mismatches[n-1].some(x=>b.reduce((a,y)=>a+parity(x&y),0)<3))
   throw Error("bad upper bank at "+n);
}
for(const[n,ww] of Object.entries(C)){
 const w=ww.map(BigInt),X=new Set(mismatches[n-1]);
 if(new Set(w).size!==w.length||w.some((x,i)=>w.slice(i+1).some(y=>!X.has(x^y))))
   throw Error("bad lower clique at "+n);
 const excluded=Number(n)===15?10:5;
 if(Number(n)===15&&w.length*(excluded+1)<=2**excluded||Number(n)!==15&&w.length<5)
   throw Error("insufficient clique");
}
}
```
