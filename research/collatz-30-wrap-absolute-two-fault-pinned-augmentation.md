# The 30-wrap absolute bank needs exactly nine fresh cells for two faults

Keep the same fifteen literal cells in the [one-fault bank](https://github.com/eliottcassidy2000/math/blob/2394ab2787888c2702496c396048a9c1676dd823/research/collatz-30-wrap-absolute-hybrid-code.md). At the same ten orders and 30-wrap cap, **nine fresh cells are necessary and sufficient** to correct two errors anywhere in the enlarged answer word (minimum distance five). The original 15 and the fresh nine all use distinct products and fit in radius **22,297**. This is a pinned-prefix optimum, not a claim that all 24-cell banks are optimal without a pinned prefix.

The support alphabet has 30 nonzero masks. Even using each mask once cannot correct two errors: singleton input differences at sites 2, 5 and 7 each hit only four masks. This is why a *new product with an old mask* now helps. In contrast, repeated masks cannot improve the one-error optimum of the old bank.

For a nonzero input difference v, let d(v) be five minus its old answer distance. For each positive d(v), at least d(v) of the fresh masks must pair oddly with v. The lower-bound replay even allows unlimited copies of each mask. At each branch one outstanding demand chooses a mask that hits it, with previously rejected mask choices removed, so the search covers every multiset. Disjoint demand supports give an additive lower bound. Eight extra reads fail in this relaxation. Nine specific factored products attain all demands, with 17 nonzero input differences at distance five. This sums deficits over *named answer differences*, not just over scales; it parallels the separation between ordinary and fresh-noise repair in the [Gilbreath theta board](https://github.com/eliottcassidy2000/math/blob/88a128c6709feb8d906fee2fc86628b6be2a1263/research/heraclitus_gilbreath_theta32_exact_distinct_renewed_noise_repair_20261215.md), without asserting a bound for the prime-gap wall.

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512], B=[1,5,9,10,530,386,36,260,72,584,144,48,96,128,768];
const fresh=[[3604,4239,1],[17789,18035,3],[20929,22297,386],[14337,15112,36],[16995,16998,260],[11912,12592,520],[16159,18565,584],[19478,19602,208],[20167,20510,48]];
const par=x=>(x.toString(2).match(/1/g)?.length??0)%2;
const mask=p=>m.reduce((a,n,i)=>a|((((p%n)^(p%(n+12)))&1)<<i),0);
for(const [a,b,x] of fresh)if(mask(a*b)!==x||a*b>=31*m[0]||Math.max(a,b)>22297)throw Error('product');
const T=[...new Set(m.flatMap(n=>Array.from({length:30},(_,i)=>i+1).flatMap(j=>Array.from({length:12*j},(_,x)=>j*n+x).filter(x=>x<31*m[0])).map(mask)))];
if(T.length!==30||T.some(x=>!A.includes(x)))throw Error('incomplete alphabet');
const C=Array.from({length:1023},(_,i)=>i+1).map(v=>[A.reduce((s,a,j)=>s|(par(a&v)<<j),0),5-B.reduce((s,a)=>s+par(a&v),0)]).filter(x=>x[1]>0);
const pop=x=>x.toString(2).replaceAll('0','').length;
function rec(next,b){
 const t=C.filter(x=>x[1]>0).map(([h,d])=>[h&next,d,pop(h&next)]);
 if(!t.length)return true;
 if(t.some(([h,d])=>!h||d>b))return false;
 t.sort((a,b)=>a[2]/a[1]-b[2]/b[1]);let mask=0,min=0;
 for(const [h,d] of t)if(!(h&mask)){mask|=h;min+=d;}
 if(min>b)return false;
 const h=t[0][0];
 for(let i=0;i<30;i++)if(h>>i&1){
  for(let x of C)if(x[0]>>i&1)x[1]--;
  const yes=rec(next,b-1);
  for(let x of C)if(x[0]>>i&1)x[1]++;
  if(yes)return true;
  next^=1<<i;
 }
 return false;
}
if(rec((1<<30)-1,8))throw Error('fewer would work');
if(Math.min(...Array.from({length:1023},(_,i)=>B.concat(fresh.map(x=>x[2])).reduce((s,a)=>s+par(a&(i+1)),0)))!==5)throw Error('distance');
```
