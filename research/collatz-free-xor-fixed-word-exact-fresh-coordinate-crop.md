# Exact fresh-coordinate crop of the 24-read bank with fixed quotient words

The [independent 24-read witness](https://github.com/eliottcassidy2000/math/blob/494a2f97eefe0190612c1e2a4ee292ed8f67f52c/research/collatz-two-error-free-xor-reserve-exact-total-24.md) uses ten added products, three forming the reserve triangle. Keep the ten full quotient words fixed, but allow different products or factorizations for those words. The exact largest fresh coordinate is **17,474,717,988**, versus 17,917,453,517 in the originally displayed factorization. This is a crop of that witness, **not** an improvement on [the unrestricted factor-side banks](https://github.com/eliottcassidy2000/math/blob/c8bb9e7b017d532c96cc163728edcd94d85be8c5/research/littlewood-collatz-fresh-product-floor-versus-factor-side.md), and the fourteen old products still use their original square.

Word 654427 binds and occurs on a single interval [304711335049469283432,304711335049469284103]. Its original product stays fixed but becomes much more balanced: 17,437,267,672 × 17,474,717,988. The crop increases no maximum product. Only one of the other nine products needs to move, by three, to find better factors for its own word.

To certify the lower bound without a factorization assumption, let y be the proposed larger coordinate. It must be at least the ceiling of the square root of the bottom of the binding interval. For each y below the claimed crop, the smallest possible other factor is x=ceil(L/y). There is no admissible choice: either x>y or xy exceeds the top of the word interval. The replay checks the entire coordinate interval, all ten product words and all table-pair distances.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,Side=2124n*v-895n,N=v*Side;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>Side||P!==u*w)throw Error('factor');return P;});}

const fresh=[["220220444031288068797","13791990179","15967270943"],["149181591117969336927","11211062577","13306641551"],["161122164267229293986","11785988863","13670653022"],["285062290626636443211","16703129109","17066400479"],["215534902668920237536","13780706386","15640337776"],["304711335049469283936","17437267672","17474717988"],["282946239688792906500","16647334450","16996489170"],["189499918808666723184","13548165068","13987127988"],["287593994427270674130","16533308046","17394824655"],["4874474481818147020","2162620220","2253966941"]], Base=evalRows(base);
const P=fresh.map(([p,a,b])=>{p=BigInt(p);a=BigInt(a);b=BigInt(b);
 if(a<1n||a>b||a*b!==p||b>17474717988n)throw Error("crop");return p;});
const W=p=>m.reduce((s,d,i)=>s|Number(p/d&1n)<<i,0);
const words=[679567,649838,183538,792326,569894,654427,120341,22806,76234,94428];
if(P.map(W).join()!==words.join()||new Set([...Base,...P]).size!==24)throw Error("words or product reuse");
const [a0,a1,a2]=P.slice(7).map(W);
if((a0^a1)!==a2||new Set(m.map((_,i)=>2*(a0>>i&1)+(a1>>i&1))).size!==4)throw Error("XOR");
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if([...Base,...P].reduce((d,p)=>d+Number((p/m[i]^p/m[j])&1n),0)<5)throw Error("distance");
const L=304711335049469283432n,R=304711335049469284103n,U=17474717988n,H=17455982787n;
if((H-1n)**2n>=L||H**2n<L)throw Error('sqrt threshold');
for(let y=H;y<U;y++){
 const x=(L+y-1n)/y;
 if(x<=y&&x*y<=R)throw Error('smaller side');
}
if(17437267672n*U!==304711335049469283936n||304711335049469283936n<L||304711335049469283936n>R)throw Error('attainment');
const G=new Set([1n,Side*Side+1n]);
for(const d of m)for(let p=d;p<=Side*Side;p+=d)G.add(p);
const A=[...G].sort((x,y)=>x<y?-1:1), hit=[];
for(let i=0;i+1<A.length;i++)if(W(A[i])===654427)hit.push([A[i],A[i+1]-1n]);
if(hit.length!==1||hit[0][0]!==L||hit[0][1]!==R)throw Error("word interval");

```
