# The minus endpoints fit a minimum-phase bank without doubling either phase

The [repeated-6016 result](https://github.com/eliottcassidy2000/math/blob/bf47b3e6b27ab668e46e6e69fe711c94cde89f38/research/collatz-quarter-phase-pinned-6016-endpoint-cost.md) raises the virtual cap to 13104 because it pins two phase-6016 reads. Pinning **exactly one** phase-6016 read leaves the exact cap at **7708**. There are twenty price-three-only fourteen-read phase multisets there with 6016 exactly once. Their minimum number of copies beyond first occurrences is two. One minimum-repeat menu uses **both** phase 6192 and phase 6016 once:
```
3612 4032 4888 5704 6016 6136 6192 7224 7316 7316 7488 7544 7544 7708
```

At T=1 this menu has physical factorizations on both rails with distance three. On minus it includes both actual **z=−1/4** endpoint products, with factors 10463577×11864769 at 6192 and 7909846×15249244 at 6016. The exact minus crop with both endpoints pinned is **15,249,244**: the 6016 factorization is already the closest possible (by the [offset-window divisor replay](https://github.com/eliottcassidy2000/math/blob/42aa8dfc3e10280e29d7825c1da8d570ac759977/research/collatz-shared-conic-four-window-offset-classification.md)). On plus, among all twenty menus without a specified offset, the exact physical crop is **12,433,727**. The menu displayed above attains it, and all twenty fail at cap minus one. These are finite T=1 statements, not an infinite Pell lift.

## Why the enumeration covers the question

The [price-three saturation](https://github.com/eliottcassidy2000/math/blob/af1c06bb48d1bce954879f8689e7307fee7460aa/research/collatz-quarter-phase-price-three-virtual-cap-and-two-repeat-obstruction.md) requires each within-scale pair to be hit exactly three times. Take one copy of 6016 out of those quotas and enumerate every residual multiset by taking the full remaining quota at an unsatisfied index, then forbidding its incident phases from later recursion. At a leaf, filter to exactly one 6016 and check all cross-scale pairs too. For each resulting phase multiset, count distinct products in its half-open quotient windows by factoring from the smaller coordinate. At most the stated phase multiplicity is needed in each. The windows are disjoint across phases, so the inventory check is independent between phases. Finally verify actual integer-table distances from each physical product. This distinguishes one prescribed endpoint from a prescribed duplicate query.

## Replay

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
function scan(cap,forced,count=1){
 let X=[];
 for(let y=1;y<=cap;y++){
  const J=a.flatMap((v,i)=>y%v?[]:[i]);
  if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
  if(y%4)throw Error("bad price-three phase");
  const word=a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;
    return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
  X.push({y,J,word});
 }
 const by=a.map((_,i)=>X.flatMap((r,j)=>r.J.includes(i)?[j]:[])),use=[],N=a.map(()=>3);
 let good=0,minRepeat=15,best=null,all=[];
 function go(block){
  if(N.every(x=>!x)){
   if(use.filter(x=>x===t).length!==count)return;
   if(use.length!==14)throw Error("weight");
   const M=Array.from({length:20},(_,i)=>use.reduce((s,j,h)=>s|((X[j].word>>i&1)<<h),0));
   if(!M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3)))return;
   good++; all.push(use.map(j=>X[j].y).sort((a,b)=>a-b)); const rr=14-new Set(use).size;if(rr<minRepeat){best=use.map(j=>X[j].y).sort((a,b)=>a-b);minRepeat=rr;}
   return;
  }
  let v=-1,J,b=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const Q=by[i].filter(j=>!(block>>BigInt(j)&1n)&&X[j].J.every(k=>N[k]>0));
   const merit=Q.length**N[i];if(!merit)return;
   if(merit<b){b=merit;v=i;J=Q;}
  }
  const B=by[v].reduce((s,j)=>s|1n<<BigInt(j),block);
  function take(i,k){
   if(!k){go(B);return;}
   for(;i<J.length;i++){
    const j=J[i],I=X[j].J;if(!I.every(v=>N[v]>0))continue;
    I.forEach(v=>N[v]--);use.push(j);take(i,k-1);use.pop();I.forEach(v=>N[v]++);
   }
  }
  take(0,N[v]);
 }
 const t=X.findIndex(x=>x.y===forced); if(t<0)return null;for(let i=0;i<count;i++)use.push(t);X[t].J.forEach(i=>N[i]-=count);go(0n);return {best,good,minRepeat,all};
}


const {all:menus,good,minRepeat}=scan(7708,6016,1);
if(scan(7707,6016,1)?.good||good!==20||minRepeat!==2)throw Error("virtual spectrum");
function row(y,rail,c,k){
 const ks=[2791,-895],R=[297,1227],v=6145,N=v*(2124*v+ks[rail]);
 const [lo,hi]=window(y,R[rail],2124+ks[rail]),l=y/4*N+lo,h=y/4*N+hi;
 const out=[],seen=new Set();
 for(let a=Math.ceil(l/c);a<=Math.min(c,Math.floor(Math.sqrt(h)));a++){
  const B=Math.max(a,Math.ceil(l/a)),E=Math.min(c,Math.floor(h/a));
  for(let b=B;b<=E;b++){const x=a*b;if(seen.has(x))continue;seen.add(x);out.push([a,b,x-y/4*N]);if(out.length===k)return out;}
 }
 return out;
}
function poll(rail,T,mandatory6192=false){
 const memo={},wins=[];
 for(const m of menus){
  if(mandatory6192&&!m.includes(6192))continue;
  const out=[];
  for(const y of new Set(m)){
   const k=m.filter(q=>q===y).length;
   let cells;if(rail&&y===6016)cells=T>=15249244?[[7909846,15249244,-376]]:[];
   else if(rail&&y===6192&&mandatory6192)cells=T>=11864769?[[10463577,11864769,-387]]:[];
   else cells=memo[y+":"+k]??=row(y,rail,T,k);
   if(cells.length<k)break;
   for(const p of cells)out.push([y,...p]);
  }
  if(out.length===14)wins.push(out);
 }
 return wins;
}
function search(i,l,h){while(l<h){let m=(l+h)>>1;if(poll(i,m).length)h=m;else l=m+1;}return [l,poll(i,l),poll(i,l-1).length];}

const best=[3612,4032,4888,5704,6016,6136,6192,7224,7316,7316,7488,7544,7544,7708];
for(const [i,k,r,C] of [[0,2791,297,12433727],[1,-895,1227,15249244]]){
 if(poll(i,C-1,Boolean(i)).length)throw Error("smaller cap");
 const board=poll(i,C,Boolean(i)).find(x=>x.map(q=>q[0]).join()===best.join());
 if(!board)throw Error("no common menu");
 const N=6145*(2124*6145+k),M=a.map(c=>(c*N-(c*(2124+k)-4*r+6144)%6144)/4);
 M.push(...M.map(x=>x+12));
 const P=board.map(([y,x,z,d])=>{
  const [l,h]=window(y,r,2124+k);
  if(x<1||z<1||Math.max(x,z)>C||x*z!==y*N/4+d||d<l||d>h)throw Error("physical window");
  return x*z;
 });
 if(new Set(P).size!==14)throw Error("distinct");
 for(let j=0;j<20;j++)for(let h=0;h<j;h++)if(P.reduce((s,p)=>s+((Math.floor(p/M[j])^Math.floor(p/M[h]))&1),0)<3)throw Error("distance");
}

```
