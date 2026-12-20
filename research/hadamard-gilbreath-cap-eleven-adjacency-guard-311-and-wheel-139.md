# Cap-eleven adjacency guard through 311 and grouped bound through 139

Euler’s [span-1826 marked tape](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js) has 141 marked offsets and 773 other even offsets. At odd start, parity excludes the odd offsets. Forced start residues through 47 cover 651 of the 773 omissions, leaving 122 named holes.

**Complete guard.** The CRT phase below covers all 773 omissions without touching the 141 marks, using factors at most **311**. Thus if all the marked values are prime at any start above 311 in this progression, they are automatically consecutive. The reverse guard sends residue r to −1826−r modulo each prime. This improves the explicit [313 guard](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md), not its lower bound. The marked tape is admissible, and the guard preserves it at every prime dividing the progression modulus, so Dickson would imply infinitely many hits. No actual hit or new height exclusion is asserted.

**Exact wheel through 139.** The maximum coverage of the 122 holes is **66**, so at least **56** named holes still need a factor above 139, and this is sharp for that wheel. The 19 primes from 53 through 139 fall into five banks of exact local capacities 14, 17, 16, 13 and 9 (sum 69). To test a hypothetical coverage of 67, each bank can lose at most two spots from its own capacity. Keep only these near-maximal masks, then join them while charging both the local loss and the overlap with the running union. Their charges telescope exactly to 69 minus global coverage. No join fits budget two; budget three succeeds and the explicit partial phase P provides a second check. This is not a count of actual primes in the holes.

Standalone exact replay (Node):

```js
const Z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826], W=[[3,2],[5,1],[7,6],[11,7],[13,4],[17,5],[19,9],[23,9],[29,14],[31,13],[37,30],[41,13],[43,19],[47,2],[53,13],[59,18],[61,59],[67,55],[71,1],[73,39],[79,41],[83,60],[89,50],[97,91],[101,47],[103,84],[107,5],[109,48],[113,109],[127,123],[131,26],[137,132],[139,76],[149,43],[151,111],[157,1],[163,87],[167,116],[173,101],[179,175],[181,151],[191,73],[193,61],[197,101],[199,37],[211,44],[223,56],[227,122],[229,12],[233,66],[239,17],[241,75],[251,9],[257,225],[263,23],[269,30],[271,138],[277,75],[281,48],[283,270],[293,7],[307,188],[311,301]], P=[[53,13],[59,1],[61,59],[67,55],[71,59],[73,23],[79,41],[83,60],[89,50],[97,62],[101,47],[103,84],[107,70],[109,48],[113,32],[127,123],[131,103],[137,132],[139,38]], G=[[[73,89,131,107],14],[[97,53,71,67],17],[[137,59,103,61],16],[[101,139,79,113],13],[[83,127,109],9]];
const H=Array.from({length:914},(_,i)=>2*i).filter(h=>!Z.includes(h));
const poss=p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(h=>(h+r)%p!==0));
const R=H.filter(h=>W.filter(([p])=>p<=47).every(([p,r])=>(h+r)%p!==0));
const ok=(b,m)=>{if(!b)throw Error(m)};
ok(Z.length===141&&H.length===773&&R.length===122,'sizes');
ok(W.every(([p,r])=>poss(p).includes(r)&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d)),'mark and prime');
ok(H.every(h=>W.some(([p,r])=>(h+r)%p===0)),'omission');
let x=1n,N=2n;
for(const [p,r] of W){let k=0n;while((x+N*k)%BigInt(p)!==BigInt(r))++k;x+=N*k;N*=BigInt(p);}
ok(x===96564354936843620323815088321931624022829572159186296042049667347424476456195883535030740825383497750068939405554700474589921n&&N===195133959955058134502488637025552252876537200920889365778484014616008832503770745901542489344429915739687480227261852231729170n,'CRT');
const masks=p=>poss(p).map(r=>R.reduce((s,h,i)=>s|((r+h)%p===0?1n<<BigInt(i):0n),0n));
const pc=x=>{let r=0;for(;x;x&=x-1n)++r;return r;};
let sum=0;
for(const [ps,claim] of G){let mx=0;const L=ps.map(masks);function go(i,s){if(i===L.length){mx=Math.max(mx,pc(s));return;}for(const t of L[i])go(i+1,s|t);}go(0,0n);ok(mx===claim,'group');sum+=mx;}
ok(JSON.stringify(G.flatMap(([ps])=>ps).sort((a,b)=>a-b))===JSON.stringify(W.filter(([p])=>47<p&&p<=139).map(([p])=>p)),'partition');
ok(P.every(([p,r])=>poss(p).includes(r))&&R.filter(h=>P.some(([p,r])=>(h+r)%p===0)).length===66,'partial');

const cutoff=(d)=>{
  const banks=G.map(([ps,b])=>{
    const seen=new Map(), L=ps.map(masks);
    function read(i,s){
      if(i===L.length){const n=pc(s);if(n>=b-d)seen.set(s,n);return;}
      for(const t of L[i])read(i+1,s|t);
    }
    read(0,0n);
    return [b,[...seen.entries()].sort((a,b)=>b[1]-a[1])];
  }).sort((a,b)=>a[1].length-b[1].length);
  function join(i,soFar,budget){
    if(i===banks.length)return true;
    const [b,L]=banks[i];
    for(const [s,n] of L){
      if(b-n>budget)break;
      const charge=b-n+pc(s&soFar);
      if(charge<=budget&&join(i+1,s|soFar,budget-charge))return true;
    }
    return false;
  }
  return join(0,0n,d);
};
ok(!cutoff(2)&&cutoff(3),'exact maximum 66');
console.log({marked:Z.length,omitted:H.length,residual:R.length,through139:66,completeThrough:W.at(-1)[0]});
```
