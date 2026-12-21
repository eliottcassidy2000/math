# Actual depth-27 chord fibre and optimal nine-read repair

The [weighted fixed-budget theorem](https://github.com/eliottcassidy2000/math/blob/0a429064525c543a768ce83e0919b8d47f13f265/research/littlewood-gilbreath-near-dyadic-all-defects-fault-budget.md) predicts twelve named depth-27 reads for one lie at seam width 5. This budget is now attained and forced on an actual consecutive-prime **chord** fibre, not holding both raw shores fixed. Later-row reports reduce it to exactly **nine**. The same nine reports also repair the shorter [full raw-shore fibre](https://github.com/eliottcassidy2000/math/blob/ec2b0680eb132b3ce19824fdb8a33fb082f19d00/research/littlewood-gilbreath-depth27-full-five-bit-consecutive-prime-fibre.md), whose depth-27 reports alone cannot even repair a single erasure.

## Actual chord fibre

Take 39 consecutive primes, normalize by (p−1)/2, and compute the first twelve depth-27 differences. All 32 initial five parity words occur with phase 47 mod60 and seven zero 32-spaced chord parities. There is a lane of twelve **literal zeros** at root 1266767, and twelve **literal ones** at root 934487. Every one of the 32 witness intervals lies below 1319741 and is independently trial-divided. The period counts of the 12 cells are (2,2,2,2,1,1,1,1); for s=5 and one wrong bit the exact same-row fixed budget is 12 by the theorem and full realization. This does not assert an adaptive same-row lower bound.

## A common nine-cell bank for both fibres

Use depth 27 positions 0 through 6, at depth 28 use position 2, and at depth 30 use position 0. Write the initial five parity differences as independent linear coordinates of weights 1,2,4,8,16. The coefficient masks of the nine reports are exactly

    1,2,4,8,16,19,21,12,15.

Indeed D^5=1+E+E^4+E^5 gives masks 19 and 21 at positions 5 and 6; D and D^3 give the two extra reports. Any nonzero difference has at least three nonzero reports (direct 31-case test below). Conversely **eight reports are impossible**, even allowing any adaptive binary queries: 32 possibilities, each with nine distinct length-eight answer transcripts for zero or one lie, require at least 288 transcripts, above 2^8. A policy that stops early can be padded with arbitrary queries without weakening its decoder, and with adaptive queries different first error positions still give distinct transcripts. Thus nine is exact in the richer report model.

This repairs parity, not the integer row or Gilbreath's actual first column. In particular the twelve-zeros and twelve-ones blocks are bulk windows.

```js
function chordWitnesses(){
 const max=1319741,D=27,L=12,n=D+L,a=new Uint8Array(max+1),ps=[],w=Array(32).fill(null);
 for(let p=2;p<=max;p++)if(!a[p]){if(p>2)ps.push(p);for(let j=p*p;j<=max;j+=p)a[j]=1;}
 for(let i=0;i+n<=ps.length;i++){
  const r=ps[i];if(r%60!==47)continue;let v=ps.slice(i,i+n).map(x=>(x-1)/2);
  if(v.slice(0,7).some((x,j)=>(x^v[j+32])&1))continue;
  for(let j=0;j<D;j++)v=v.slice(1).map((x,k)=>Math.abs(x-v[k]));
  const z=v.slice(0,5).reduce((x,v,j)=>x|((v&1)<<j),0);
  if(!w[z])w[z]=[r,ps[i+n-1],v];
 }
 const isp=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
 for(const [r,p,y] of w){let v=[];for(let x=r;x<=p;x++)if(isp(x))v.push((x-1)/2);
  if(v.length!==n||v.slice(0,7).some((x,j)=>(x^v[j+32])&1))throw Error("chord or prime");
  for(let j=0;j<D;j++)v=v.slice(1).map((x,k)=>Math.abs(x-v[k]));
  if(v.join()!==y.join())throw Error("actual lane");
 }
 return w;
}
const w=chordWitnesses();
if(JSON.stringify(w)!=="[[1266767,1267307,[0,0,0,0,0,0,0,0,0,0,0,0]],[977927,978359,[1,2,0,0,0,1,1,1,1,0,0,0]],[673427,673943,[0,11,0,0,0,1,0,10,0,11,0,0]],[577007,577513,[1,1,0,0,0,0,1,1,1,1,0,0]],[849587,850081,[0,0,1,0,0,0,1,0,0,0,1,0]],[91967,92381,[1,0,1,0,0,1,0,1,1,0,1,0]],[488207,488633,[0,1,1,0,0,1,1,0,0,1,1,0]],[765467,765971,[1,1,1,0,0,0,0,1,1,1,1,0]],[185327,185753,[0,0,0,1,0,0,0,1,0,0,0,1]],[228587,228989,[1,0,0,1,0,1,1,0,1,0,0,1]],[489887,490367,[0,1,0,1,0,1,0,1,0,1,0,1]],[185987,186397,[1,1,0,1,0,0,1,0,1,1,0,1]],[442007,442469,[0,0,1,1,0,0,1,1,0,0,1,1]],[196307,196831,[1,0,1,1,0,1,0,0,1,0,1,1]],[953507,954097,[0,1,1,1,0,1,1,1,0,1,1,1]],[1238747,1239269,[1,1,1,1,0,0,0,0,1,1,1,1]],[575867,576377,[0,0,0,0,1,9,1,9,0,8,0,8]],[477047,477671,[1,0,0,0,1,0,0,0,1,0,0,0]],[330167,330661,[0,1,0,0,1,0,1,1,0,1,0,0]],[438287,438827,[1,1,0,0,1,1,0,0,1,1,0,0]],[1319147,1319741,[0,0,1,0,1,1,0,1,0,0,1,0]],[1847,2131,[1,0,1,0,1,0,1,0,1,0,1,0]],[567767,568201,[0,1,1,0,1,0,0,1,0,1,1,0]],[226007,226531,[1,1,1,0,1,1,1,0,1,1,1,0]],[105467,105943,[0,0,0,1,1,1,1,0,0,0,0,1]],[69767,70181,[1,0,0,1,1,0,0,1,1,0,0,1]],[1062407,1062979,[0,1,0,1,1,0,1,0,0,1,0,1]],[16547,16931,[1,1,0,1,1,1,0,1,1,1,0,1]],[369947,370441,[0,0,1,5,1,5,0,2,0,0,1,11]],[622187,622709,[1,0,1,1,1,0,1,1,1,0,5,1]],[440567,441053,[0,1,1,1,1,0,0,0,0,1,1,1]],[934487,934919,[1,1,1,1,1,1,1,1,1,1,1,1]]]")throw Error("witnesses");
const bit=x=>{let b=0;while(x){b^=1;x&=x-1;}return b;};
const mask=[1,2,4,8,16,19,21,12,15];let mn=9;
for(let v=1;v<32;v++)mn=Math.min(mn,mask.reduce((a,x)=>a+bit(v&x),0));
if(mn!==3||!(32*9>2**8))throw Error("distance");
function replay(a){
 const T=a.map(([, ,r])=>{let u=r.slice(),b=u.slice(0,7).map(x=>x&1);
 for(let j=1;j<=3;j++){u=u.slice(1).map((x,i)=>Math.abs(x-u[i]));if(j===1)b.push(u[2]&1);if(j===3)b.push(u[0]&1);}return b;});
 return Math.min(...T.flatMap((x,i)=>T.slice(i+1).map(y=>x.reduce((s,v,j)=>s+(v!==y[j]),0))));
}
if(replay(w)!==3||replay([[36108421,36109049,[0,0,0,0,0,1,0]],[51361,51673,[1,0,0,0,0,0,1]],[3098341,3098789,[0,1,0,0,0,0,0]],[29055721,29056309,[1,1,0,0,0,1,1]],[10828621,10829201,[0,0,1,0,0,1,1]],[3319861,3320377,[1,0,1,0,0,0,0]],[95881,96269,[0,1,1,0,0,0,1]],[14389261,14389901,[1,1,1,0,0,1,0]],[356761,357229,[0,0,0,1,0,1,0]],[2625241,2625761,[1,0,0,1,0,0,1]],[21632641,21633253,[0,1,0,1,0,0,0]],[41900821,41901473,[1,1,0,1,0,1,1]],[2054761,2055197,[0,0,1,1,0,1,1]],[5263561,5263997,[1,0,1,1,0,0,0]],[723721,724117,[0,1,1,1,0,0,1]],[15036481,15036997,[1,1,1,1,0,1,2]],[4964461,4964893,[0,0,0,0,1,0,1]],[43553401,43554097,[1,0,0,0,1,1,0]],[8779621,8780173,[0,1,0,0,1,1,1]],[2128501,2128993,[1,1,0,0,1,0,0]],[42961,43397,[0,0,1,0,1,0,0]],[1900201,1900609,[1,0,1,0,1,1,1]],[6180661,6181229,[0,1,1,0,1,1,0]],[2808601,2809069,[1,1,1,0,1,0,1]],[34125361,34125929,[0,0,0,1,1,0,1]],[4160041,4160473,[1,0,0,1,1,1,2]],[1700761,1701269,[0,1,0,1,1,1,1]],[22225081,22225717,[1,1,0,1,1,0,0]],[31306081,31306549,[0,0,1,1,1,0,0]],[38308441,38308981,[1,0,1,1,1,1,1]],[11934781,11935361,[0,1,1,1,1,1,0]],[29368021,29368597,[5,5,1,1,1,0,1]]])!==3)throw Error("both actual banks");
```
