# Minimum shape dictionary for all marked entrances

Extend the [six-slope atlas](https://github.com/eliottcassidy2000/math/blob/e3c20963db1bfbf44bbadbb5e0e790404cd1e98d/research/gilbreath-mod-five-marked-entrance-six-slopes.md) to ask for one library preserving the exact admissible minimum at every positive scale and all eight unit entrances mod 30. Following the [unmarked nine-shape atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md), retain every winner when there is a tie.

The exact minimum is **22 words**. Twenty occur as unique minimizers, so are compulsory:
```
53 87 120 124 155 168 170 171 211 248 340 341 598 667 683 812 852 853 903 936
```
After removing winner sets already hit by a compulsory word, the only constraints are to hit each of **{808,940}** and **{83,215}**. They are disjoint and neither contains a compulsory word. Thus there are exactly four smallest labeled libraries. For u=1 alone there are fifteen compulsory words and the same two pairs, giving seventeen words. The formerly optional reflection pair {170,683} becomes compulsory in both directions: at s=21, u=1 forces 170, whereas u=19 forces 683. The difference lives in the entrance restriction, not in a change to the torsion diagram.

The per-chart last strict exceptions, in order u=1,7,11,13,17,19,23,29, are 29601,29172,41041,21021,29172,69069,21021,69069. Therefore **69070** is the least common eventual onset. There is no surviving post-onset tie, by the same residue-ray cutoff. These are admissibility statements only.

The certificate below uses the previously verified unique least-slope table and verifies it again against every residue and all 1024 words. Every unlisted scale has that winner uniquely; thus all covering constraints consist of the seven distinct eventual winners and the finite sets in the capture window. The pruned scan uses the forced common divisor as its lower bound and includes equality when looking for competitors.
```js
const P=[3,5,7,11,13],L=15015,I=[0,1,2,3,4,5,5,4,3,2,1,0];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:1024},(_,w)=>{
 let z=[0],j=0;for(const t of I)z.push(z.at(-1)+(t?((w>>j++&1)?t:-t):0));let h=Math.min(...z);z=z.map(x=>x-h);
 return {w,z,T:z.reduce((a,b)=>a+b,0), masks:P.map(p=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,m)=>{let t=0,A=1;for(const x of z){t=(t+2*(m+s*x))%p;A|=1<<t;}return A!==(1<<p)-1;}).reduce((a,x,m)=>a+(x?(1<<m):0),0)))};
});
const all=[];for(const u of [1,7,11,13,17,19,23,29]){
for(const b of W)for(let i=0;i<2;i++){const p=P[i];b.masks[i]=Array.from({length:p},(_,s)=>{let mask=0;for(let m=0;m<p;m++){let t=u%p,ok=true;for(const x of b.z){t=(t+2*(m+s*x))%p;if(!t){ok=false;break;}}if(ok)mask|=1<<m;}return mask;});}
const tab=[[155,155,155,341,155],[812,812,120,812,812],[87,211,87,903,87]];
const pass=(v,s,m)=>P.every((p,i)=>v.masks[i][s%p]>>(m%p)&1);
let bad=[],ties=[],checks=0,cut=0;
for(let r=1;r<=L;r++){
 const D=gcd(r,L),a=W[tab[(r*u)%3][(r*(u**3))%5]];if(!P.every((p,i)=>a.masks[i][r%p])||W.some(b=>b!==a&&b.T<=a.T&&P.every((p,i)=>b.masks[i][r%p])))throw Error("bad minimum "+r);let m=D;while(!pass(a,r,m))m+=D;
 if(m>L)throw Error("CRT");
 cut=Math.max(cut,13*(m-D));
 for(let s=r;s<=13*(m-D);s+=L){
  let best=s*a.T+13*m,out=[[a.w,m]];
  for(const b of W){
   if(b===a||!P.every((p,i)=>b.masks[i][r%p]))continue;
   if(b.T<=a.T)throw Error("bad slope");
   for(let j=D;s*b.T+13*j<=best;j+=D){
    checks++;if(!pass(b,r,j))continue;
    let score=s*b.T+13*j;
    if(score<best){best=score;out=[];}out.push([b.w,j]);break;
   }
  }
  if(out[0][0]!==a.w)bad.push({s,value:2*best,prior:2*(s*a.T+13*m),out});
  else if(out.length>1)ties.push({s,value:2*best,out});
 }
}
bad.sort((a,b)=>a.s-b.s);ties.sort((a,b)=>a.s-b.s);

const rows=[...bad,...ties].map(z=>({s:z.s,w:z.out.map(x=>x[0]).sort((a,b)=>a-b)}));
for(const w of new Set(tab.flat()))rows.push({s:"eventual",w:[w]});
all.push(...rows.map(r=>({...r,u})));console.log([u,bad.length,ties.length,bad.at(-1)?.s]);
}
const forced=[...new Set(all.filter(r=>r.w.length===1).map(r=>r.w[0]))].sort((a,b)=>a-b);
const left=[...new Set(all.filter(r=>!r.w.some(x=>forced.includes(x))).map(r=>String(r.w)))];
console.log(JSON.stringify({forced,left}));
if(forced.join()!=="53,87,120,124,155,168,170,171,211,248,340,341,598,667,683,812,852,853,903,936"||left.sort().join(";")!=="808,940;83,215")throw Error("dictionary mismatch");
```
