# A freely chosen fresh XOR reserve costs one query

On the same twenty tables and square, keeping all fourteen original reads, it takes **exactly ten** fresh physical products to correct two errors and have a full rank-two XOR triangle among the fresh reads. This is one extra query beyond the [unconstrained optimum](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md), and one less than forcing the previously named reserve. The first three new products below, at phases 2760, 5704 and 2976, are the new reserve. The full bank reaches distance five, with no phase above 7708.

### Lower bound by intersecting two constraints

Drop the twin indexed by 144. The other nine twins each need two more distinctions, but every possible read contributes at most two of those distinctions. If only nine products are added, every one must therefore use its full two.

The complete quotient-word inventory has 1671 events: begin at product 1 and scan all multiples of every one of the twenty denominators through the square. Between consecutive events, every quotient is constant. There are exactly **69 distinct words** that distinguish two retained twins. This set is sum-free in the required sense: it contains no three distinct words x,y,z with x XOR y=z. Thus an XOR reserve cannot be assembled out of nine such reads, even with the factorability condition dropped. The calculation checks the full twenty-bit words, not only the nine twin-pair projections. Distinct physical reads of the same word cannot bypass it: a rank-two full-four-pattern reserve requires all three words distinct.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const extra=[[2760,0,"10191875070","10232766907"],[5704,5,"13714168483","15716220997"],[2976,0,"10531604239","10677669816"],[4264,-2,"12265396548","13136319208"],[3948,-3,"10364677212","14393269377"],[7611,-3,"16052313269","17916046716"],[7611,9,"16907287854","17010060804"],[7708,1,"16542800338","17606408286"],[7488,26,"16599917161","17045039258"],[4032,1,"10098060503","15087616823"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PB=products(base),PE=products(extra);
if(new Set([...PB,...PE]).size!==24)throw Error('repeat');
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);
let d=20;for(let i=0;i<20;i++)for(let j=0;j<i;j++)d=Math.min(d,dist([...PB,...PE],i,j));
if(d!==5||Array.from({length:10},(_,i)=>dist(PB,i,i+10)).some(x=>x!==3))throw Error('distance');
const p0=new Set();for(const z of m){const [x,y,w]=PE.slice(0,3).map(p=>Number(p/z&1n));if((x^y)!==w)throw Error('XOR');p0.add(2*x+y);}if(p0.size!==4)throw Error('rank');
const X=new Set([1n]);
for(const b of m)for(let p=b;p<=R;p+=b)X.add(p);
const U2=new Set();let max=0;
for(const p of X){
 const v=m.reduce((w,b,i)=>w|(Number(p/b&1n)<<i),0);
 let h=0;
 for(let j=0;j<10;j++)if(j!==5)h+=(v>>j^v>>(j+10))&1;
 max=Math.max(max,h);
 if(h===2)U2.add(v);
}
if(X.size!==1671||U2.size!==69||max!==2)throw Error('full word inventory');
for(const x of U2)for(const y of U2)if(x!==y&&U2.has(x^y))throw Error('zero-cost triangle');

```