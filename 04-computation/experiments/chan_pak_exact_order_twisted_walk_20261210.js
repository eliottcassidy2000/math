// Exact mod-3 balanced-tail and weighted-order controls.
'use strict';
const off=[[1,1],[1,2],[2,1],[2,2]], bits=x=>x.toString(2).padStart(6,'0').split('').map(Number);
function step([d,u],b,m){const c=b?32:16;return [(d+2*u)%m,c*(d+u)%m]}
const tails=Array.from({length:64},(_,x)=>bits(x)).filter(w=>w.reduce((x,y)=>x+y,0)===3);
if(tails.length!==20||off.some(s=>new Set(tails.map(w=>w.reduce((u,b)=>step(u,b,3),s).join())).size!==4))
 throw Error('balanced mod-3 tail');
for(let order=100;order<=10000;order++){
 const j=Math.round((order-4)/11),n=2*j,k=order-4-5*n;
 if(n%2||Math.abs(k-n/2)>5||k<0||k>n||5*n+k+4!==order)throw Error('weighted order');
}
for(const m of [9,15,25,35]){
 const n=26;let f=Array.from({length:n+1},()=>new Set());f[0].add(m+4);
 for(let i=0;i<n;i++){
   const g=Array.from({length:n+1},()=>new Set());
   for(let k=0;k<=i;k++)for(let x of f[k])for(let b=0;b<=1;b++){
        const [d,u]=step([Math.floor(x/m),x%m],b,m);g[k+b].add(d*m+u);
   }
   f=g;
 }
 for(let k=n/2-5;k<=n/2+5;k++){
   const scalar=new Set([...f[k]].map(x=>(Math.floor(x/m)+x%m)%m));
   if(scalar.size!==m)throw Error('finite fixed-inventory scalar check');
 }
 console.log('mod '+m+': all targets at each of eleven consecutive orders with '+n+' letters');
}
console.log('all 20 balanced tails cover each off-axis input mod 3');
