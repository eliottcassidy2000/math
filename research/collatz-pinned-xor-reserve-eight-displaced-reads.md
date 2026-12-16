# A pinned XOR reserve needs exactly eight displaced repair reads

On the original twenty-table T=1373 minus board, keep the fourteen physical products and all three [closed XOR reserve products](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md) at phases 2944, 1472, and 1516. **Eight** more distinct physical products in the same square are necessary and sufficient for distance five. This saves one from the [nine-addition centered completion](https://github.com/eliottcassidy2000/math/blob/1fa43cdd748d2f5a295408cc233eef000e8a9161/research/weil-collatz-two-lie-nine-centered-physical-reads.md): 25 total reads when the reserve is pinned, versus [23 with no reserve requirement](https://github.com/eliottcassidy2000/math/blob/2105faea1ba14316105cb9ce5071135eaccadd3e/research/heraclitus_collatz_nine_displaced_reads_sharp_physical_two_error_20261216.md).

The repair uses four distinct projected patterns, each paid for by **two different products**. In decimal bitmask notation they are 1301, 147, 73 and 545. In particular, a code-level permission to repeat a pattern and a physical permission to reread a product are not the same. The eight physical products have largest product 209564616094290258641, below the maximum of the original fourteen.

For the lower bound, allow every integer product in the square, whether factorable or not. After the pinned reads, only eleven labeled pairs are deficient. Their deficits are all 1 or 2. Each quotient bit changes only at a multiple of its table parameter. The complete jump sweep projects every half-open interval to its mask on these pairs and collects the first two available integer products per mask. Two suffice for the relaxation: any third copy of a mask can never improve a threshold of at most two. The dynamic program uses the sets of pairs hit once and twice, processes each mask with its stock of 0, 1, or 2, and counts the minimum number of reads reaching the demands. The integer relaxation already needs eight. The displayed factors attain eight physically, and the replay checks all 190 pairs. This is fixed finite-table decoding, not Collatz descent or an adaptive lower bound.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PB=products(base);
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);

const reserve=[2944n,1472n,1516n].map(y=>y*N/4n), old=[...PB,...reserve];
if([2944n,1472n,1516n].some(y=>y*v/4n>U))throw Error('reserve factor');
const A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){let d=5-dist(old,i,j);if(d>0)A.push([i,j,d]);}
const mask=P=>A.reduce((s,[i,j],k)=>s|((Number((P/m[i]^P/m[j])&1n))<<k),0);
const F=(1<<A.length)-1,D=A.reduce((s,[i,j,d],k)=>s|(d===2?1<<k:0),0);
const spans=new Map();
for(let p=1n;p<=R;){let q=m.reduce((s,h)=>{const z=(p/h+1n)*h;return z<s?z:s;},R+1n);
 const b=mask(p);if(b){if(!spans.has(b))spans.set(b,[]);spans.get(b).push([p,q]);}p=q;
}
function solve(stock){
 const key=F|(D<<A.length);let Q=new Map([[0,[]]]);
 for(const [b,ys] of stock)if(b){
  const T=new Map(Q);for(const [k,L] of Q){
   if(L.length>=9)continue;let one=k&F,two=k>>A.length;
   for(let j=0;j<Math.min(2,ys.length);j++){
    const t=two|(one&b&D),u=one|b;if(t===two&&u===one)break;
    const z=u|(t<<A.length),prev=T.get(z);
    if(!prev||prev.length>L.length+j+1)T.set(z,[...L,...ys.slice(0,j+1)]);
    one=u;two=t;
   }
  }Q=T;
 }
 return Q.get(key);
}
function istock(cap=R){
 const stock=new Map();for(const [b,L] of spans){const q=[];for(const [x,y] of L){for(let p=x;p<y&&p<=cap&&q.length<2;p++)if(!old.includes(p))q.push(p);if(q.length>=2)break;}stock.set(b,q);}return stock;
}
const r=solve(istock());

const witness=[["136485285490908116540","10424440310","13092816634",1301],["136485285490908116541","10448588079","13062557779",1301],["161122164267229293738","10544861802","15279684769",147],["161122164267229293740","16121764324","9994077635",147],["168679489045241924757","10840070979","15560736583",73],["168679489045241924761","15048637243","11208954427",73],["209564616094290258640","12705512990","16493990936",545],["209564616094290258641","16550365937","12662234593",545]];
const extraP=witness.map(([p,x,y,b])=>{
 const P=BigInt(p),i=BigInt(x),j=BigInt(y);
 if(i<1n||j<1n||i>U||j>U||i*j!==P||mask(P)!==b)throw Error('physical factors');
 return P;
});
if(A.length!==11||spans.size!==104||r?.length!==8||new Set([...old,...extraP]).size!==25)throw Error('exact budget');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist([...old,...extraP],i,j)<5)throw Error('distance');

```
