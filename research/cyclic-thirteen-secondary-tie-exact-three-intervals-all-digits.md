# Three rational intervals give the exact secondary tie law at every 13-adic depth

On the marked sixteen-edge sign-preserving 5+1 support, first minimize peak height and then total correction, with exact runner scores and ternary depth a>=8. The [third-digit enumeration](https://github.com/eliottcassidy2000/math/blob/f598f69d4f47634eda13734ea545bc7044fbbd9b/research/cyclic-thirteen-zero-reversal-secondary-ties-at-third-prime-digit.md) found 17 tied phases. A sweep of the normalized residue parameter closes the classification **at every 13-adic depth b>=1**.

Write M=40·13^b and u the representative of 3^(−a) modulo M in [0,M). There are two secondary optima exactly when u/M lies in the union of these three intervals:
```
(13/45, 7/24),    (28/45, 5/8),    (43/45, 23/24).
```
The endpoints and the internal breakpoints of these intervals are never sampled at b>=1. In every tied phase there are three peak minimizers, precisely two of which attain minimum total; they differ by the same signed quadrilateral 0–4–12–8–0. The third costs an additional 2·13^b·3^a. The union has measure 1/120.

More explicitly, among the 12·13^(b−1) depth phases the number of ties is
```
(13^(b−1) + c_b)/10,
c_b = −1, −13, 1, −17 for b ≡ 1,2,3,0 mod 4, respectively.
```
Thus the first counts are 0, 0, 17, 218, 2,856, 37,128. This is an all-digit result for one marked support, not for other repairs.

## Why evaluating finitely many rational cells is enough

In the earlier cut formula the correction register has edge residues r_e=(-n_e u mod M), where the fixed numerator vector n is a circulation on the directed support. Set x=u/M and w_e={−n_e x}. Every allowed normalized edge value is w_e+t_e for an integer t_e. Conservation becomes an integer divergence condition on t, with the right side equal to minus the divergence of w. On any interval with all floors floor(−n_e x) fixed, that right side is constant because n itself is a circulation.

At a nonzero residue, sign preservation requires t_e>=0. For a proposed peak, whether the top integer lift of an edge is admitted is determined by the ordering of w_e, with equal values broken by the fixed offsets 40+n_e. Consequently peak-optimal and secondary-optimal **integer lift vectors** depend only on the floors and the ordering. Total correction is ordered by sum t_e since sum w_e is common to the candidates. The split points are therefore rational numbers with denominators dividing |n_e| or |n_e−n_f| for some distinct entries. The replay enumerates the 1,512 open cells between all such breaks and checks one mediant per cell by cut feasibility and cotree enumeration. Nine elementary cells have ties and merge to the three intervals above. All break denominators are at most 180, but u/M is reduced and M>=520, so no endpoint or interior break is itself an actual phase.

## Counting phases from the intervals

Modulo 520 the representatives u use exactly the twelve classes
```
1,3,9,27,81,107,209,243,289,321,347,443.
```
Indeed the inverse powers of 3 have order 4 modulo 40 and order 3·13^(b−1) modulo 13^b, because 3³−1=26 has one factor 13. The two periods are coprime. Hence for each listed class r, u=520j+r over 0<=j<13^(b−1). Count the j in each displayed interval by one floor and one ceiling. The leading coefficient is 12 times the total interval length, or 1/10. The remainder depends only on 13^(b−1) modulo 360 (the lcm of the endpoint denominators), whose period divides 12. Evaluating 12 residues gives the four-cycle displayed above.

## Replay: rational cells

This reuses the finite cut and chord-coordinate checks from the earlier papers, replacing the dense phase loop by one mediant per cell.

```js
const r=(()=>{
const E=[[4,0,-60],[0,8,-135],[0,9,-30],[10,0,-105],[1,4,-24],[6,1,-24],[8,2,-180],[2,10,-60],[2,11,-120],[6,4,-72],[4,12,-36],[12,6,-96],[12,8,-45],[11,9,-120],[9,12,-150],[12,10,-45]];
const vs=[...new Set(E.flatMap(x=>x.slice(0,2)))], V=new Map(vs.map((x,i)=>[x,i]));
const cuts=[];
for(let z=1;z<(1<<V.size)-1;z++){
 const I=[],O=[];
 E.forEach(([i,j],e)=>{let x=z>>V.get(i)&1,y=z>>V.get(j)&1;
  if(x&&!y)O.push(e); if(y&&!x)I.push(e);});
 cuts.push([I,O]);
}
const mod=(x,m)=>(x%m+m)%m;

const masks=cuts.map(([I,O])=>[I.reduce((x,e)=>x|1<<e,0),O.reduce((x,e)=>x|1<<e,0),O.length]);
const maskE=E.map(e=>e[2]);function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
function solveFor(M,u){
 const P=1;const ans=[];
 const div=new Int32Array(cuts.length),Ii=new Int32Array(cuts.length),Oo=new Int32Array(cuts.length);
 for(let a=0;a<P;a++){
 const r=E.map(x=>mod(-x[2]*u,M)), L=r.map((v,e)=>v+M*(v===0&&E[e][2]<0));
 for(let i=0;i<cuts.length;i++){let x=0,y=0;for(const e of cuts[i][0])x+=L[e];for(const e of cuts[i][1])y+=r[e];div[i]=x-y;Ii[i]=x;Oo[i]=y;}
 let h=Infinity;
 for(const z of new Set(r)){
  const too=r.reduce((x,t,j)=>x|((t>z)<<j),0);
  let k=0;for(let e=0;e<E.length;e++)k=Math.max(k,(L[e]-r[e])/M+((too>>e)&1));
  if(M*k+z>=h)continue;
  for(let i=0;i<cuts.length;i++){
   const o=masks[i][2];if(o)k=Math.max(k,Math.ceil((div[i]+M*pop(masks[i][1]&too))/(M*o)));else if(div[i]>0)k=Infinity;
   if(M*k+z>=h)break;
  }h=Math.min(h,M*k+z);
 }
 const U=r.map(v=>v+M*Math.floor((h-v)/M));
 const sums=cuts.map(([I,O],i)=>O.reduce((s,e)=>s+U[e],0)-Ii[i]);
 const v=[...new Set(E.map(e=>40+e[2]))].sort((x,y)=>x-y).find(v=>{
  let bad=0;for(let j=0;j<E.length;j++)if(U[j]===h&&40+E[j][2]>v)bad|=1<<j;
  for(let j=0;j<E.length;j++)if(L[j]>U[j]-((bad>>j)&1)*M)return false;
  return masks.every((x,i)=>sums[i]>=M*pop(bad&x[1]));
 });
 if(v===undefined)throw Error('no peak offset');
 ans.push([h,v]);u=mod(u*((2*M+1)/3),M);
 }
 return ans;
}
const par=vs.map((_,i)=>i), root=i=>par[i]===i?i:root(par[i]);const tree=[],chords=[];
E.forEach(([i,j],e)=>{const a=root(V.get(i)),b=root(V.get(j));if(a===b)chords.push(e);else{tree.push(e);par[a]=b;}});
const incident=vs.map(()=>[]);for(const e of tree)for(const i of E[e].slice(0,2))incident[V.get(i)].push(e);
const order=[];
function orient(i,prev){for(const e of incident[i])if(e!==prev){const [a,b]=E[e],u=V.get(a)===i?V.get(b):V.get(a);orient(u,e);order.push([u,i,e,V.get(a)===u?1:-1]);}}
orient(0,-1);
if(order.length!==tree.length||chords.length!==7)throw Error('marked cycle rank');
function countFor(M,u,T){
 const P=T.length, levels=[],div=vs.map(()=>0),y=E.map(()=>0);
 for(let phase=0;phase<P;phase++){
  const [h,v]=T[phase],r=E.map(x=>mod(-x[2]*u,M));
  const L=r.map((x,i)=>x+M*(x===0&&E[i][2]<0)),U=r.map((x,i)=>x+M*Math.floor((h-Number(40+E[i][2]>v)-x)/M));
  let t=0, hist={},min=Infinity,winners=[];const place=(e,x,sg)=>{const [i,j]=E[e];div[V.get(i)]+=sg*x;div[V.get(j)]-=sg*x;};
  function go(k){
   if(k===chords.length){
    const d=div.slice();
    for(const [i,j,e,sg] of order){
     const x=-sg*d[i];if(x<L[e]||x>U[e]||mod(x,M)!==r[e])return;
     y[e]=x;d[j]+=d[i];d[i]=0;
    }
    if(d[0])throw Error('unbalanced');
    const sum=y.reduce((a,b)=>a+b);hist[sum]=(hist[sum]??0)+1;t++;if(sum<min){min=sum;winners=[];}if(sum===min)winners.push(y.slice());return;
   }
   const e=chords[k];for(let x=L[e];x<=U[e];x+=M){y[e]=x;place(e,x,1);go(k+1);place(e,x,-1);}
  }
  go(0);if(!t)throw Error('optimal bound has no witness');
  let S=Object.keys(hist).map(Number).sort((a,b)=>a-b);
  levels.push([phase,t,hist[S[0]],S[1]===undefined?0:(S[1]-S[0])/M,h,v,S[0],winners.length===2 ? E.flatMap(([i,j],k)=>winners[0][k]===winners[1][k]?[]:[[i,j,(winners[1][k]-winners[0][k])/M]]) : []]);
  u=mod(u*((2*M+1)/3),M);
 }
 return levels;
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
const denominators=[...new Set(E.flatMap(a=>[-a[2],...E.map(b=>Math.abs(a[2]-b[2]))]).filter(Boolean))];
const BK=new Map();for(const d of denominators)for(let i=0;i<=d;i++){let g=gcd(i,d);BK.set((i/g)+"/"+(d/g),[i/g,d/g]);}
const Bk=[...BK.values()].sort((a,b)=>a[0]*b[1]-a[1]*b[0]);const hits=[],H={},moves={};let len=0;
const normal=x=>JSON.stringify(x);
for(let j=0;j<Bk.length-1;j++){
 const [a,b]=Bk[j],[c,d]=Bk[j+1],num=a+c,den=b+d;
 const v=countFor(den,num,solveFor(den,num))[0],key=normal([v[1],v[2],v[3],v[7]]);
 H[key]=(H[key]??0)+1;
 if(v[2]>1){hits.push([a,b,c,d,v[1],v[2],v[3],v[7]]);moves[JSON.stringify(v[7])]=(moves[JSON.stringify(v[7])]??0)+1;len+=c/d-a/b;}
}
const cells=hits.map(x=>x.slice(0,4).join("/")).join(",");
if(Bk.length!==1513||cells!=="13/45/11/38,11/38/20/69,20/69/7/24,28/45/71/114,71/114/43/69,43/69/5/8,43/45/109/114,109/114/22/23,22/23/23/24"||
 hits.some(x=>x[4]!==3||x[5]!==2||x[6]!==2)||Object.keys(moves).join()!=="[[4,0,-1],[0,8,-1],[4,12,1],[12,8,1]]")
 throw Error("tie cells");
return true;})();r;
```

## Replay: exact count law

```js
const R=[1,3,9,27,81,107,209,243,289,321,347,443];
const floor=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d);
for(let b=1;b<=12;b++){
 const L=13n**BigInt(b-1);let ties=0n;
 for(const r of R)for(const [a,d,c,e] of [[13,45,7,24],[28,45,5,8],[43,45,23,24]]){
  const lo=520n*BigInt(a)*L-BigInt(r*d),hi=520n*BigInt(c)*L-BigInt(r*e);
  ties+=-floor(-hi,520n*BigInt(e))-floor(lo,520n*BigInt(d))-1n;
 }
 if(10n*ties-L!==[-17n,-1n,-13n,1n][b%4])throw Error('phase law');
}
```
