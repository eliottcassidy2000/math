# An unbounded zero-middle tag cost can collapse to one bit at the apex

This extends the [zero-middle interval coloring](https://github.com/eliottcassidy2000/math/blob/79e7a98e36614bb3eec74bb36740a9722d33c9ce/research/gilbreath_zero_middle_selector_interval_coloring.md), and distinguishes it from [preserving all arm pairs](https://github.com/eliottcassidy2000/math/commit/d2448dd90294e8e747fc1413ae19322210e7554f) and [decoding a single known apex symbol directly](https://github.com/eliottcassidy2000/math/blob/eac4ff3a184f69dc00ea6564afed3c8833184a9b/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md). A tag means a shared deterministic color on the common arm-height domain, followed by a Cartesian join within color and by the final screen.

## First distinguish two output contracts

For screened zero-ended seeds (0,x,y,0), retain d=|x−y| until after joining. At d=0 both genuine arm heights are the same h. Keep every h in their common allowed domain C; fixing the zero fiber means the genuine apex support is {0}. If the final screen accepts multiples of m up to H, the zero-fiber conflict graph joins distinct heights in one residue class mod m at distance at most H. Its chromatic number is the largest count in any length-H closed interval in one residue class. Such an interval produces a clique. Conversely, greedy coloring in increasing height needs at most that many colors, since all earlier neighbors of a height lie in one length-H interval including that height.

If the downstream contract keeps *only the union over all d*, assume the d>0 fibers are treated exactly and delete the conflict edges whose differences are already genuine elsewhere. This graph still gives the exact zero-fiber tag cost: adding a pooled pair that produces an already genuine apex never enlarges the union. But the remaining graph is not necessarily an interval graph. This is not a lower bound against a direct symbolic evaluator of the apex.

## Arbitrarily large separation

Take positive a and k≥2, and the six half-gaps
```
(a, a+1, a, a+2k, a+2k−1, a+2k).
```
Their centered screens at depth two are ({0}, O, O, {0}), where O={1,3,…,2k−1}. At depth three the screens are (O,E,O), at depth four (O,O), at depth five E, where E={0,2,…,2k}. These claims follow from the gcd, range and normalized Pascal tests: every central window has gcd of differences 1 and range 2k, and the binary Pascal masks give odd, even, odd at depth three, odd, odd at depth four and even at depth five. The two outer windows at depth two are (a,b,a) with b different from a and allow only zero: the raw range equals the gcd, and normalized Pascal parity is even. The actual depth-two row is (0,2k−1,2k−1,0), so its *actual* seam is on d=0, not merely an alternative branch of the screen.

The d=0 conflict graph is K_k, so its exact tag price is k symbols (ceil(log2 k) fixed bits). For d>0 with x≤y, the exact apex is |d−2x| if x≤d and d if x≥d. All pairs x,y∈O pass the intervening screens: the arm magnitudes are odd and no larger than 2k−1. The genuine union is exactly {0,2,…,2k−4}. In fact when d≤2k−4 the apex is at most d, and at the largest d=2k−2 there is only (x,y)=(1,2k−1), giving 2k−4. Every even height from 0 to 2k−4 is attained by x=1 and d from 2 to 2k−2. The **only** pooled d=0 difference not in the genuine union is 2k−2; its one edge joins 1 to 2k−1. The apex-only union costs precisely two symbols (one bit), even as the fiberwise cost goes to infinity. In either contract, evaluating the known diagonal pairs directly is a different protocol.

### Conditional consecutive-prime realization

If a and k are positive multiples of 105, the prescribed seven offsets are admissible. Dividing their offsets by 2 gives (0,a,2a+1,3a+1,4a+1+2k,5a+4k,6a+6k). Modulo each of 3,5,7 these offsets are just 0 or 1; the physical offsets are all even; primes >7 cannot be covered by seven labels. For each unwanted position between the first and last label, choose a distinct prime larger than the entire span; impose on the start the congruence making that position divisible by the chosen prime. None divides a required label. Combine these congruences by CRT. The seven resulting linear forms on one progression are still admissible: for primes dividing the progression step none of them vanishes, and for other primes the progression parameter reaches every start residue. [Dickson's linear-forms conjecture](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/dense-clusters-of-primes-in-subsets/B49458BB98CB2D9C93ACF3BB09B4B08D) would give infinitely many starts with all seven labels prime; for sufficiently large starts every unwanted position is composite. Hence Dickson implies an unbounded cost for the **actual d=0 fiber** on consecutive-prime screens, even though there is a one-bit repair when taking the apex union.

## Unconditional finite scan

Test centered depths 1–32 on odd primes below 250,000, requiring both outer screens to be {0}, a permitted central 0, and a nonempty genuine zero fiber. The scan found 108 cones. Exact fiber tag counts 1,2,3,4,5,8 occur with frequencies 52,25,18,9,3,1. First three-symbol example: 3331,3343,3347,3359,3361,3371,3373. The largest screened fiber has eight symbols at 177109,177113,177127,177131,177167,177173,177209; here the actual middle difference is nonzero. The genuine apex union is {0,2,4,6,8,10,12}, so a single bit separating 1 and 15 suffices for that union. Largest cost *on the actual zero fiber* in the scan is four symbols at 28111–28201 (actual depth-two row (0,5,5,0)). For the apex-only union the exact d>0 fibers leave 95 edgeless and 13 nonempty bipartite conflict graphs, so none of these 108 cones needs more than one bit for this zero-fiber patch. This finite observation does not establish that bound universally.

## Replay
```js
function scan(N,D){
 const S=new Uint8Array(N),p=[];for(let a=2;a*a<N;a++)if(!S[a])for(let b=a*a;b<N;b+=a)S[b]=1;
 for(let a=3;a<N;a+=2)if(!S[a])p.push(a);
 const g=p.slice(1).map((a,i)=>(a-p[i])/2);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function A(t,i){let lo=g[i],hi=lo,h=0,b=0;for(let k=0;k<=t;k++){const v=g[i+k];lo=Math.min(lo,v);hi=Math.max(hi,v);h=gcd(h,Math.abs(v-g[i]));if((k&t)===k)b^=v;}
 if(!h)return [0,0,1];const l=(b&(h&-h))?h:0,m=2*h;return [l,l+m*Math.floor((hi-lo-l)/m),m];}
 const at=(a,v)=>v>=a[0]&&v<=a[1]&&(v-a[0])%a[2]===0;
 let actualZero=null,globalThree=null,examples=[],global={zero:0,one:0,more:0};let ct={fixed:{},conditional:{}},mx={fixed:0,conditional:0},w={fixed:null,conditional:null},three={fixed:null,conditional:null};
 for(let t=1;t<=D;t++){
 const base=Array.from({length:g.length-t},(_,i)=>A(t,i));
 for(let i=0;i<g.length-t-3;i++){
  const l=base[i],r=base[i+3];if(l[0]||r[0])continue;
  const kind=l[1]||r[1]?"conditional":"fixed";
  const mid=A(t+1,i+1),f=A(t+3,i);if(mid[0]||f[0])continue;
  const as=[base[i+1],base[i+2],A(t+1,i),A(t+1,i+2),A(t+2,i),A(t+2,i+1)].sort((a,b)=>(a[1]-a[0])/a[2]-(b[1]-b[0])/b[2]);
  const C=[]; for(let h=as[0][0];h<=as[0][1];h+=as[0][2])if(as.every(a=>at(a,h)))C.push(h);
  if(!C.length)continue;
  const bins=new Map();let num=1;
  for(const h of C){
   const key=h%f[2];if(!bins.has(key))bins.set(key,{vals:[],start:0});
   const b=bins.get(key);b.vals.push(h);while(h-b.vals[b.start]>f[1])b.start++;num=Math.max(num,b.vals.length-b.start);
  }
  ct[kind][num]=(ct[kind][num]??0)+1;
  const ex={t,primes:p.slice(i,i+t+5),C,f,A:as,ends:[l,r],num};
  
   if(kind==="fixed"){ 
    let aa=g.slice(i,i+t+4);for(let k=0;k<t;k++)aa=aa.slice(1).map((x,j)=>Math.abs(x-aa[j]));if(aa[1]===aa[2]&&(!actualZero||actualZero.num<num))actualZero={...ex,actual:aa};
    const exA=as;
    const L=A(t+1,i),R=A(t+1,i+2),K=A(t+2,i),J=A(t+2,i+1);
    const xA=base[i+1],yA=base[i+2],ok=new Set();
    for(let x=xA[0];x<=xA[1];x+=xA[2])if(at(L,x))for(let y=yA[0];y<=yA[1];y+=yA[2])if(at(R,y)){
     const d=Math.abs(x-y),l=Math.abs(x-d),r=Math.abs(y-d),a=Math.abs(l-r);
     if(at(mid,d)&&at(K,l)&&at(J,r)&&at(f,a))ok.add(a);
    }
    const Adj=C.map(a=>C.map((b,j)=>a!==b&&at(f,Math.abs(a-b))&&!ok.has(Math.abs(a-b))?j:-1).filter(j=>j>=0));
    if(!Adj.some(a=>a.length))global.zero++;else{
     let two=true; const col=new Map();
     for(let j=0;j<C.length;j++)if(!col.has(j)){
      const q=[j]; col.set(j,0);
      for(let n=0;n<q.length;n++)for(let s of Adj[q[n]]){
       if(!col.has(s)){col.set(s,1-col.get(q[n]));q.push(s);}else if(col.get(s)===col.get(q[n]))two=false;
      }
     }
     global[two?"one":"more"]++;
    }
    for(let a of C)for(let b of C)for(let d of C)if(a<b&&b<d&&[b-a,d-b,d-a].every(h=>at(f,h)&&!ok.has(h))){globalThree??={...ex,ok:[...ok],triangle:[a,b,d]};}
    if(num===8||i===0)examples.push({ ...ex,mid,ok:[...ok] });
   }
if(num>=3)three[kind]??=ex;
  if(num>mx[kind]){mx[kind]=num;w[kind]=ex;}
 }
 }
 return {N,D,ct,mx,w,three,actualZero,global,globalThree,examples};
}
console.log(JSON.stringify(scan(250000,32), null, 2));
```
