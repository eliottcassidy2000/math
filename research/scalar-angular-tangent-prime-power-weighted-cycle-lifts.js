const p=3,h=3,Q=p**h,n=4,P=Array.from({length:h+1},(_,i)=>p**i),units=Array.from({length:Q},(_,i)=>i).filter(i=>i%p);
const mod=(a,m)=>(a%m+m)%m,inv=(a,m)=>units.find(x=>a*x%m===1);
let seed=87;const rnd=m=>(seed=(1664525*seed+1013904223)>>>0)%m;
function solve(E){const F=[],age=[];for(let t=1;t<=h;t++){let C=Array.from({length:n},(_,i)=>i);for(const [u,v,H] of E)if(H>=t&&C[u]!==C[v]){const a=C[u],b=C[v];C=C.map(z=>z===b?a:z);}age[t]=new Set(C).size;}
const get=(u,v,A=new Set())=>{if(u===v)return [Q,h];A.add(u);for(const [i,j,H,r] of F){if(i!==u&&j!==u)continue;const k=i===u?j:i;if(A.has(k))continue;let z=get(k,v,A);if(z){const H0=Math.min(H,z[1]),m=P[H0];return [(z[0]===Q?1:z[0])*(i===u?r:inv(r,m))%m,H0];}}return null;};
for(const e of E.slice().sort((a,b)=>b[2]-a[2])){const [u,v,H,r]=e,z=get(u,v);if(!z)F.push(e);else if(z[1]<H||z[0]%P[H]!==r)return 0;}
return (p-1)**(age[1]-1)*p**(age.slice(2).reduce((s,v)=>s+v-1,0));}
let good=0;
for(let t=0;t<250;t++){
 const E=[],w=[1,...Array.from({length:n-1},()=>units[rnd(units.length)])];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const H=rnd(h+1);if(!H)continue;const m=P[H];E.push([i,j,H,t%2?w[j]*inv(w[i]%m,m)%m:units[rnd(units.length)]%m]);}
 let brute=0;
 for(const a of units)for(const b of units)for(const c of units){const x=[1,a,b,c];if(E.every(([u,v,H,r])=>mod(x[v]-r*x[u],P[H])===0))brute++;}
 if(solve(E)!==brute)throw Error(JSON.stringify([E,solve(E),brute]));if(brute)good++;
}
console.log([250,good]);
