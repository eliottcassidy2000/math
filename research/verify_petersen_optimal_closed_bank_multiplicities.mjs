// node research/verify_petersen_optimal_closed_bank_multiplicities.mjs
import assert from 'node:assert/strict';
function census(cc,P,minimal){const out=[];function comps(n,k,f,a=[]){if(k===1){f([...a,n]);return;}for(let j=0;j<=n;j++)comps(n-j,k-1,f,[...a,j]);}
for(let d=0;d<8;d++){let z=[];let A=2*cc[d]-25*d;
for(let T=0;T<=A/3;T++){let S=A-3*T; let H=(S-T+5*d)/4,O=(3*T-S+5*d)/8;if(!Number.isInteger(H)||!Number.isInteger(O))continue;
const counts={};let examples={};comps(S,10,sp=>{const Si=[0,0,0,0,0];P.forEach(([i,j],u)=>{Si[i]+=sp[u];Si[j]+=sp[u];});comps(T,5,t=>{const o=t.map((v,i)=>(Si[i]-v-T-2*d+4*O)/4);if(o.some(a=>!Number.isInteger(a)))return;const h=P.map(([i,j],u)=>(t[i]+t[j]+d-2*O+2*(o[i]+o[j])-sp[u])/2);if(h.some(a=>!Number.isInteger(a)))return;const w=[...h,...o];let k=Math.max(0,...w.map(a=>-a));for(let m of minimal){let v=w.reduce((a,b,i)=>a+((m>>i&1)?b:0),0),count=w.filter((_,i)=>m>>i&1).length;if(count===8&&v<d)return;if(count>8)k=Math.max(k,Math.ceil((d-v)/(count-8)));}counts[k]=(counts[k]??0)+1;examples[k]??=w;});});if(Object.keys(counts).length)z.push({H,O,T,S,counts,examples});}out.push([d,z]);}return out;}
const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push([i,j]);
const masks=[];
for(let w=1;w<32;w++){let size=w.toString(2).replaceAll('0','').length;if(size!==2&&size!==4)continue;let m=0;for(let i=0;i<5;i++)if(w>>i&1)m|=1<<(10+i);P.forEach(([i,j],u)=>{if(((w>>i)^(w>>j))&1)m|=1<<u;});masks.push(m);}
for(let i=0;i<5;i++){let m=31<<10;P.forEach(([a,b],u)=>{if(a!==i&&b!==i)m|=1<<u;});masks.push(m);}
const f=z=>z.map(([r,L])=>L.map(x=>[x.H,x.O,x.T,x.S,x.counts]));
const costs=[0,22,30,44,52,70,78,92];
assert.deepEqual(f(census(costs,P,masks)),[[[0,0,0,0,{"0":1}]],[[5,-1,1,16,{"1":440,"2":120}]],[[5,0,0,10,{"0":12,"1":100}]],[[6,1,1,10,{"0":20,"1":30}]],[[6,2,0,4,{"0":10}]],[[9,2,1,12,{"0":30,"1":20}]],[[9,3,0,6,{"0":10}]],[[10,4,1,6,{"0":5}]]]);
const short=f(census([0,24,0,0,0,0,0,0],P,masks))[1].map(([h,o,t,s,cts])=>[h,o,t,s,cts[0]??0]).filter(x=>x.at(-1));
assert.deepEqual(short,[[4,0,3,14,120]]);
console.log('Optimal banks enumerated in all eight classes.');