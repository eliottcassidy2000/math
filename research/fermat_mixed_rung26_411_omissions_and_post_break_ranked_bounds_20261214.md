# Mixed Fermat rung 26: 411–416 omissions

**Fixed-bank quotient result.** Keep all small-prime slots, and keep the twelve marked large-prime slots. At rung 26, minimum required distance **136672**, one can omit **411 large slots** (410 nonzero and slot 0). The existing 416 upper bound remains. This improves [the 410-omission construction](https://github.com/eliottcassidy2000/math/blob/2a11ae0053cb361007f677f05c8500bd763f0190/research/fermat_phase_mixed_rung25_exact_packets_20261214.md#rung-26-410416-and-an-explicit-higher-rung-dual). The last exact rung of the original saturation staircase stays [rung 25](https://github.com/eliottcassidy2000/math/blob/f10e1285e473577b32973ae75d070fbc43715c90/research/fermat_phase_mixed_rung25_exact_packets_20261214.md). At even distance 136672 the fault budget may be read as 68,335 wrong replies plus one erasure. None of this asserts full-phase recovery or primality.

The witness uses the rung-25 bank as a starting point, adding individual omitted slots and swapping them while controlling the **named** lag-8, lag-12 and lag-28 loads. At rung 26 the final load ranges at these three lags are respectively **171–176**, **214–220**, and **125–130**. The replay checks every remaining lag, crediting the full small bank's 1211 separation guarantee only when the two phase residues differ modulo four. The swap heuristic is not used in the proof.

## Ranked dual prices after the staircase breaks

At rung k the required distance is 136802−5k. A slot with cut weights (w8,w12,w28) costs a·w8+b·w12+c·w28. Since pairs at each of these named lags can have identical small-prime answers, the total budget is exactly bounded by 64[a(46+5k)+b(90+5k)+c·5k]. We sort actual unused slots by cost, excluding the twelve marked slots. This extends the method of [the secondary-lag break](https://github.com/eliottcassidy2000/math/blob/d7823e5d0cd562e958239a2cb0f4ab3432c6a9c6/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md) and the [constant dual price](https://github.com/eliottcassidy2000/math/blob/2a11ae0053cb361007f677f05c8500bd763f0190/research/fermat_phase_mixed_rung25_exact_packets_20261214.md): choose the price for the finite requested length rather than using one cap for every k.

Including slot zero, the resulting upper bounds at rungs 26 through 37 are:

| Rung | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 |
| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| Upper bound | 416 | 430 | 445 | 459 | 473 | 488 | 502 | 516 | 530 | 544 | 558 | 571 |

The constant dual gives 545, 559, 573 in the last three columns. These are bounds for arbitrary physical omissions, not just rotation packets. The next step is to match them constructively or exclude their near-balanced decks with the named parity-cycle constraints.

## Exact replay

The table entries used by the replay are [rung,a,b,c,upper bound including zero,positive excess if one more slot were omitted]. At the proposed upper bound including zero, adding one more omission requires that many **nonzero** slots, so their cheapest total already exceeds the budget.

```js
const p=274177,keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let i=0,a=2**19%p;i<64;i++,a=4*a%p)C.push(a);

const S=[431,597,1070,1187,1724,2388,3641,4070,4112,4153,4280,5187,5785,6896,8385,8811,8906,9552,10084,11009,11714,13697,13735,13837,13869,14564,16612,16826,17163,18759,18992,19844,20491,20770,20934,21630,22029,22281,23140,25315,25529,26551,26921,27584,29695,30053,30387,31158,31959,33540,34339,37010,37833,38608,38971,40490,40877,41006,41063,41605,42023,44248,44701,46281,46856,47307,48141,48590,49106,49458,51084,52275,52298,52785,53357,53679,53740,53781,53963,54077,54166,55025,55099,55348,56167,56509,56974,57513,57869,58143,58325,59086,59217,59461,60749,60767,61031,61033,62162,62974,63037,64985,65077,65085,65120,65619,65792,66448,67098,67506,67634,67923,68395,68480,68652,68841,71978,72835,73667,73681,74873,75036,75182,76345,77753,77882,78810,79376,79817,80371,81613,81964,82230,82319,82586,83080,83802,84949,85643,86520,86753,88553,88637,89124,89955,92560,93402,94881,95373,96063,97677,98033,98953,99486,99608,100869,101075,102116,102562,103868,105678,106085,106204,107010,107315,107978,108054,108654,109565,110075,110153,110336,110669,110679,111448,112217,113738,114451,116138,116442,116531,117618,118293,119094,120180,120212,120314,122317,122845,123538,124014,124724,124773,124941,125642,126137,126573,126837,126966,130123,130863,131681,131896,133201,134160,134287,134323,134862,136071,138106,139315,139854,139890,140017,140976,142281,142496,143314,144054,147211,147340,148040,148535,149236,149404,149453,150163,150639,151332,151860,153863,153965,153997,155083,155884,156559,157646,157735,158039,160439,161960,162729,163508,163841,164024,164102,164612,165523,166123,166199,166862,167167,167973,168092,168375,168499,170309,171615,172061,173102,173308,174569,174691,175224,176144,176500,178114,178804,179296,180775,181617,184222,185053,185540,187424,187657,188534,189228,190375,191097,191591,191858,191947,192213,192564,193806,194360,194801,195367,196295,196424,197832,198995,199141,199304,200510,201342,202199,205336,205525,205697,205782,206543,206671,207079,207729,208385,208558,209057,209092,209100,209192,211140,211203,212015,213144,213146,213410,213428,214716,214960,215091,215852,216034,216308,216664,217203,217668,218010,218829,219078,219152,220011,220100,220214,220396,220437,220498,220820,221392,221879,221902,223093,224719,225071,225587,226036,226870,227321,227896,229476,229929,232154,232572,233114,233171,233300,233687,235206,236344,237167,239838,240637,242218,243019,243790,244124,244482,246593,247256,247626,248648,248862,251037,251896,252148,252547,253243,253407,253686,254333,255185,255418,257014,257351,257565,259613,260308,260340,260442,260480,262463,263168,264625,265271,265366,265792,267281,268392,268990,269897,270024,270065,270536,271789,272453,272990,273107,273580,273746];
if(S.length!==410||new Set(S).size!==410||S.some(k=>!k||keep.has(k)))throw Error("physical slots");
const W=S.map(k=>C.map(x=>R[x*k%p]));
const result=[];
for(let h=1,q=4;h<=32;h++,q=4*q%p){
 let d=0;for(let x=0,y=0;x<p;x++,y=(y+q)%p)d+=R[x]^R[y];
 const load=Array.from({length:64},(_,i)=>W.reduce((n,w)=>n+(w[i]^w[(i+h)&63]),0));
 const m=d+(h%4?1211:0)-Math.max(...load);
 if(m<136672)throw Error(JSON.stringify({h,m,load}));
 result.push([h,m,Math.min(...load),Math.max(...load)]);
}
if(JSON.stringify(result.filter(x=>[8,12,28].includes(x[0])))!=="[[8,136672,171,176],[12,136672,214,220],[28,136672,125,130]]")throw Error("named distances");

const eligible=[];
for(let k=1;k<p;k++)if(!keep.has(k)){
 const word=C.map(t=>R[t*k%p]);
 eligible.push([8,12,28].map(g=>word.reduce((s,b,j)=>s+(b^word[(j+g)&63]),0)));
}
const tab=[[26,2,1,10,416,64],[27,3,1,11,430,32],[28,2,1,9,445,92],[29,2,1,9,459,4],[30,3,1,11,473,80],[31,3,1,8,488,32],[32,3,1,8,502,56],[33,3,1,7,516,64],[34,3,1,7,530,128],[35,3,1,7,544,192],[36,2,1,6,558,60],[37,3,1,7,571,64]];
for(const [k,a,b,d,total,margin] of tab){
 const cap=64*((46+5*k)*a+(90+5*k)*b+5*k*d);
 const vals=eligible.map(([x,y,z])=>a*x+b*y+d*z).sort((u,v)=>u-v);
 const s=vals.slice(0,total).reduce((x,y)=>x+y,0);
 if(s-cap!==margin||margin<=0)throw Error(JSON.stringify({k,s,cap,margin}));
}
console.log({rung26:411,checked:tab.length});

```
