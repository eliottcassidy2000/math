// Exhaustive signed-form replay. Run with Node.
const mod=(v,m)=>(v%m+m)%m, masks=n=>Array.from({length:1<<n},(_,i)=>i);
function sg(a,z){return a.map((v,i)=>z>>i&1?-v:v)}
function diff(a){return a.slice(1).map((v,i)=>a[i]-v)}
function evalRow(a,L){let b=a;for(const z of L)b=sg(diff(b),z);return b[0]}
function allR(a){if(a.length===1)return [a[0]];return masks(a.length-1).flatMap(z=>allR(sg(diff(a),z)))}
function seq(n,p){
 if(n===1)return [];
 const tail=seq(n-1,p);
 for(const m of masks(n-1)){
  const cs=Array.from({length:n},(_,i)=>evalRow(Array.from({length:n},(_,j)=>+(i===j)),[m,...tail]));
  if(cs.every(v=>v%p))return [m,...tail];
 }
 throw Error("missing unit read");
}
let n=0;
for(const [p,m,r] of [[3,3,5],[5,5,4],[3,9,4],[5,25,3]]){
 const tail=seq(r,p), s2=seq(r-1,p);
 const stage1=[0,...Array.from({length:r},(_,i)=>1<<i),...Array.from({length:r-2},(_,i)=>(1<<(i+2))-1)];
 let alt=0;for(let i=1;i<r-1;i+=2)alt|=1<<i;
 for(let id=0;id<m**r;id++){
  const a=Array.from({length:r},(_,i)=>Math.floor(id/m**i)%m), sq=x=>mod(x*x,m);
  const y=stage1.map(z=>sq(evalRow(sg(a,z),tail))).concat([0,alt].map(z=>sq(evalRow(sg(diff(a),z),s2))));
  const brute=new Set(masks(r).flatMap(z=>allR(sg(a,z))).map(sq)).size===1;
  if((new Set(y).size===1)!==brute)throw Error([p,m,r,id]);
  n++;
 }
}
if(n!==23054)throw Error(n);
console.log(n);
