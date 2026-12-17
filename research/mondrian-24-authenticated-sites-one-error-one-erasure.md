# A few authenticated tiles repair the mixed-fault cut obstruction

Use the [nearby binary comparison model](https://github.com/eliottcassidy2000/math/commit/81d42db863dce9ce8002637fbcf203de28e7eb41) on the fixed 24-tile diagram, at maximum full-area error 5986. A tile returns just match/nonmatch. A fixed authenticated bank cannot be corrupted or erased; a disjoint ordinary bank can suffer one wrong report and one flagged erasure. The goal is certification of the published layout, not full decoding of an unrelated rival.

With ordinary reads alone the task is impossible even if all tiles are read: there are nine realizable 3-tile cuts, and the two explanations can split two discrepancies and erase the third. At least five authenticated sites are necessary. The exact numbers of additional ordinary reads at specified authentication budgets are:
```
authenticated sites      5   6   7   8
least ordinary reads    12   9   6   4
optimal auth sets        6  24 341 4737
```
For five, one optimum authenticates {6,10,14,19,21} and reads ordinarily {8,9,11,13,15,16,17,18,20,22,23,24}. For eight, an optimum authenticates {6,8,10,11,14,15,16,20} and reads ordinarily {19,21,23,24}.

Proof: a feasible cut is barred immediately if it meets the authenticated bank. Every other cut must meet the ordinary bank in four sites: this is sufficient by the cut containment in each geometric rival, and necessary by realizing the cut with a unit slide and placing the two corruptions and erasure on its at most three read sites. Hence an authenticated set must hit all nine size-three cuts before ordinary observations can help. Exhaust their exact cover search first; then four-cover the unhit cuts for each allowed authenticated set. The certificate enumerates only the named cut masks, not numerical coordinate layouts. Only the 22 physically changing labels enter the authentication menu; including the two other labels cannot improve any listed budget and does not tie because the successive optima strictly decrease.

```js
function frontier(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}

const pop0=pop;
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function cuts(G,s,step=1){
 const a=vertices(G),e=G.map(g=>g.map(x=>a.indexOf(x))), result=new Map;
 for(let f=1;f<1<<(a.length-2);f++){
   const f0=f<<1;let d=0,v=0;
   for(let i=0;i<24;i++){
    const [x,y]=e[i];if(((f0>>x)^(f0>>y))&1){d|=1<<i;v=Math.max(v,step*s[i]);}
   }
   if(!result.has(d)||result.get(d)>v)result.set(d,v);
 }
 return result;
}
const X=cuts(V,h),Y=cuts(H,w);
function minimal(ds){let chosen=[];for(const s of [...new Set(ds)].sort((a,b)=>pop(a)-pop(b)))if(!chosen.some(v=>(v&s)===v))chosen.push(s);return chosen;}
function optimize(D,q){
 if(!D.length)return [0,1,0];
 if(D.some(x=>pop(x)<q))return null;
 function explore(k){
  let seen=new Set,hit=new Set;
  function go(s,t){
   if(seen.has(s))return;seen.add(s);let need=0,edge=0,best=24;
   for(const d of D) {
    const n=q-pop(s&d);
    if(n>t)return;
    if(n>0){const m=pop(d&~s);if(m-n<best){need=n;edge=d;best=m-n;}}
   }
   if(!need){hit.add(s);return}
   let m=edge&~s;for(;m;m&=m-1)go(s|(m&-m),t-1);
  }go(0,k);return hit;
 }
 for(let k=q;k<=24;k++){let s=explore(k);if(s.size)return [...s]}
}


const raw=[...new Set([...X,...Y].filter(([,c])=>c<=5986).map(x=>x[0]))], D=raw.filter(x=>pop(x)<4), U=raw.reduce((a,b)=>a|b,0);const labels=Array.from({length:24},(_,i)=>i).filter(i=>U>>i&1),show=s=>labels.filter(i=>s>>i&1).map(i=>i+1);const out=[];
for(let k=5;k<=8;k++){
 let best=99, ct=0,w;
 function go(i,n,s){
  if(!n){if(!D.every(x=>x&s))return;
  const other=raw.filter(d=>!(d&s));
  const B=other.length?optimize(other,4):[0];
  const j=pop(B[0]);
  if(j<best){best=j;ct=0;w=[show(s),show(B[0])];}if(j===best)ct++;return;}
  for(let j=i;j<=labels.length-n;j++)go(j+1,n-1,s|1<<labels[j]);
 }
 go(0,k,0);out.push([k,best,ct,w]);}
return [raw.length,D.length,labels.length,out];
}
const r=frontier();
if(String(r.slice(0,3))!=="542,9,22"||JSON.stringify(r[3].map(x=>x.slice(0,3)))!=="[[5,12,6],[6,9,24],[7,6,341],[8,4,4737]]")throw Error(JSON.stringify(r));
```

This is a fixed schedule and always-authenticated fault convention. It makes no claim about adaptive authentication or a common erasure budget that also hits the protected sites.
