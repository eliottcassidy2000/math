# Exact even distances four and six on the 30-wrap board

On the same fixed board as the [odd-distance formula](https://github.com/eliottcassidy2000/math/blob/99833cb142b2863c6d2b06982746f38b19a32079/research/collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md), **distance four needs exactly 19 literal cells and distance six needs exactly 28**. The witness radii are 21,721 and 22,297, not claimed minimal. Distance four handles one error and one erasure; six handles two errors and one erasure.

The weighted lower bound remains 8n≥37d, and both explicit banks meet it after rounding. Each row is a distinct product and each nonzero input difference is tested. The 47-mask base at distance ten is also certified below, at the level of masks. Together with the [37-row distance-eight increment](https://github.com/eliottcassidy2000/math/blob/803beae380de4c90457404e17989bf9c8524383f/research/collatz-thirty-wrap-absolute-literal-distance-eight-increment.md), these bases give the exact unlimited-multiplicity count ceil(37d/8) at **all even d≥4**, since prepending the step adds precisely 37 to both bounds. This iteration is not a claim of unlimited fresh products on the fixed literal board. Distance two is not settled here.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512];
const weights=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]], rel=[[8,64,72],[32,4,36],[8,512,520],[383,512,895],[256,960,64,128,512]];
const bank=[[[386,21484,21721],[8,3148,5956],[96,18710,18949],[520,11912,12592],[10,15927,16481],[208,19478,19602],[208,19334,19748],[36,14504,14938],[36,14337,15112],[3,17789,18035],[584,16862,17791],[1,3661,4173],[768,14102,14182],[128,4643,9137],[257,15459,15812],[48,20242,20434],[5,19379,20497],[260,16996,16997],[530,17843,19615]],[[257,15459,15812],[3,17789,18035],[3,17651,18176],[144,11227,11336],[36,14504,14938],[36,14337,15112],[36,14319,15131],[584,16862,17791],[584,16159,18565],[208,19478,19602],[208,19334,19748],[768,14102,14182],[768,14017,14268],[48,20242,20434],[48,20167,20510],[72,17162,17480],[128,4643,9137],[5,19379,20497],[5,19362,20515],[8,3148,5956],[96,18710,18949],[530,17843,19615],[260,16996,16997],[386,21484,21721],[386,20929,22297],[1,3661,4173],[520,11912,12592],[10,15927,16481]]];
const ten=[530,32,48,2,5,584,386,3,768,208,208,9,386,520,768,260,36,3,128,48,72,768,36,768,5,8,208,530,3,10,36,584,96,5,72,208,36,48,2,144,9,36,257,386,386,584,5];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const mask=P=>M.reduce((s,n,i)=>s|((((P%n)^(P%(n+12)))&1)<<i),0);
const available=new Set();
for(const n of M)for(let j=1;j<=30;j++)for(let P=j*n;P<j*(n+12)&&P<31*M[0];P++)available.add(mask(P));
if(available.size!==A.length||A.some(a=>!available.has(a)))throw Error('incomplete masks');
if(weights.reduce((s,[v,w])=>s+w,0)!==37||A.some(a=>weights.reduce((s,[v,w])=>s+w*p(v&a),0)>8))throw Error('dual');
const dist=T=>Math.min(...Array.from({length:1023},(_,i)=>T.reduce((s,a)=>s+p(a&(i+1)),0)));
for(let k=0;k<2;k++){
 const cells=bank[k],d=4+2*k,R=[21721,22297][k],P=new Set();
 if(cells.length!==Math.ceil(37*d/8))throw Error('count');
 for(const [a,x,y] of cells){const q=x*y;if(q>=31*M[0]||P.has(q)||Math.max(x,y)>R||mask(q)!==a)throw Error('cell');P.add(q);}
 if(dist(cells.map(x=>x[0]))!==d)throw Error('distance');
}
if(ten.length!==47||ten.some(x=>!available.has(x))||dist(ten)!==10)throw Error('ten');
```
