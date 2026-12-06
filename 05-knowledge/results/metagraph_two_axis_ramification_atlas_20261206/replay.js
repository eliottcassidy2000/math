'use strict';
const n=6,E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
const K=(1<<E.length)-1;
const ok=(b,s)=>{if(!b)throw Error(s)};
function board(k){
 const R=Array(n).fill(0);
 for(let i=0;i<n-1;i++) R[i]|=1<<(i+1);
 for(const [l,[i,j]] of E.entries())if((k>>l)&1)R[i]|=1<<j;else R[j]|=1<<i;
 return R;
}
function H(R){
 const D=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let m=1;m<D.length;m++)for(let i=0;i<n;i++)if(D[m][i])for(let j=0;j<n;j++)
  if(!(m>>j&1)&&(R[i]>>j&1)) D[m|1<<j][j]+=D[m][i];
 return D.at(-1).reduce((a,b)=>a+b,0);
}
const blue=k=>E.every(([i,j],l)=>
 ((k>>l)&1)===((k>>E.findIndex(([r,s])=>r===n-1-j&&s===n-1-i))&1));
const R=Array.from({length:K+1},(_,k)=>board(k)), mass=R.map(H), rows=new Map();
for(const [k,h] of mass.entries()){
 const j=mass[K-k],key=h+','+j, a=rows.get(key)??[0,0];a[blue(k)?0:1]++;rows.set(key,a);
}
const Q=[...new Set(mass)].sort((a,b)=>a-b);
for(const a of Q)for(const b of Q)ok(String(rows.get(a+','+b))===String(rows.get(b+','+a)),'symmetry');
ok(!rows.has('19,27')&&rows.has('19,25')&&rows.has('19,29'),'interior hole');
const a=199,b=295,p=[0,2,3,1,4,5];
ok(mass[a]===33&&mass[b]===33&&mass[K-a]===33&&mass[K-b]===37,'different returns');
ok(blue(a)===blue(b),'same color');
for(let i=0;i<n;i++)for(let j=0;j<n;j++)ok(((R[a][i]>>j)&1)===((R[b][p[i]]>>p[j])&1),'source iso');
const degree=r=>r.map(x=>x.toString(2).replace(/0/g,'').length);
ok(degree(R[a]).join()===degree(R[b]).join(),'same degree word');
console.log({observedHeights:Q,orderedCells:rows.size,holes:Q.length**2-rows.size,example:{blue:blue(a),score:degree(R[a]),neighbors:[mass[K-a],mass[K-b]]},edges19:[rows.get('19,25'),rows.get('19,29')]});
const fs=typeof require==='function'?require('fs'):null;
function svg(){
 const d=25,o=59,L=o+d*Q.length+18;
 const e=['<svg xmlns="http://www.w3.org/2000/svg" width="'+L+'" height="'+(L+26)+'" viewBox="0 0 '+L+' '+(L+26)+'">','<rect width="100%" height="100%" fill="#ffffff"/>','<g font-family="sans-serif" fill="#192e42" text-anchor="middle">','<text x="'+(L/2)+'" y="19" font-weight="bold">Order six: count-pair wiring</text>'];
 for(const [i,a] of Q.entries()) {
  e.push('<text x="'+(o+d*i+d/2)+'" y="48" font-size="11">'+a+'</text>');
  e.push('<text x="41" y="'+(o+d*i+16)+'" font-size="11">'+a+'</text>');
  for(const [j,b] of Q.entries()){
   const cell=rows.get(a+','+b), color=!cell?'#f2f4f7':cell[0]&&cell[1]?'#5479ac':cell[0]?'#8dbaf0':'#333b47';
   e.push('<rect x="'+(o+d*j)+'" y="'+(o+d*i)+'" width="24" height="24" fill="'+color+'"'+(a===19&&b===27?' stroke="#d14226" stroke-width="2"':'')+'><title>'+a+' to '+b+': blue '+(cell?.[0]??0)+', black '+(cell?.[1]??0)+'</title></rect>');
  }
 }
 e.push('<text x="'+L/2+'" y="'+(L+9)+'" font-size="11">Gray: no line · Dark: black only · Light blue: blue only · Blue-gray: both</text></g></svg>');
 return e.join('\n')+'\n';
}
if(fs&&process.argv[2])fs.writeFileSync(process.argv[2],svg());
else if(typeof publish==='function')publish(svg());
