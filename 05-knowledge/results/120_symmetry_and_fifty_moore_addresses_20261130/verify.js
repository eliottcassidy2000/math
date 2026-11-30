const assert=require("node:assert/strict");
const range=n=>Array.from({length:n},(_,i)=>i);
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];}
const e=n=>range(n).flatMap(i=>range(n).slice(i+1).map(j=>[i,j]));
const E=e(5), all=(1<<E.length)-1;
const idx=(E,i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const masks=new Set();
for(const p of perms(range(5))){
 let m=0;for(let i=0;i<5;i++)m|=1<<idx(E,p[i],p[(i+1)%5]);
 masks.add(Math.min(m,all^m));
}
const sheets=[...masks];assert.equal(sheets.length,6);
function outer(g){
 return sheets.map(m=>{
  let u=0;
  E.forEach(([i,j],k)=>{if(m&(1<<k))u|=1<<idx(E,g[i],g[j]);});
  return sheets.indexOf(Math.min(u,all^u));
 });
}
const permutations=perms(range(5)), six=permutations.map(outer);
assert.equal(new Set(six.map(String)).size,120);
function fix(g,rev){
 const E=e(g.length), seen=new Set(); let count=0;
 for(let k=0;k<E.length;k++){
  if(seen.has(k))continue;
  count++;let j=k,p=0;
  do{
   seen.add(j);
   const [x,y]=E[j].map(i=>g[i]);p^=(x>y?1:0)^rev;
   j=idx(E,x,y);
  }while(j!==k);
  if(p)return 0n;
 }
 return 1n<<BigInt(count);
}
const A=[];
for(const [n,action] of [[5,permutations],[6,six]])for(let r=0;r<=3;r++){
 const ext=action.map(g=>[...g,...range(r).map(x=>n+x)]),sum=v=>ext.reduce((s,g)=>s+fix(g,v),0n);
 const pow=x=>1n<<BigInt(x),u=r*(r-1)/2;
 const predicted=pow((n+r)*(n+r-1)/2)+20n*pow(u+(n===5?3*r+4:2*r+5))+24n*pow(u+(n===5?r+2:2*r+3));
 const predConv=n===5?(r===0?960n:0n):(r<=1?10n*pow(9+3*r)+20n*pow(3+r):0n);
 assert.equal(sum(0),predicted);assert.equal(sum(1),predConv);
 if(r<=1)A.push([Number(predicted/120n),Number(predConv/120n),Number((predicted+predConv)/240n)]);
}
assert.deepEqual(A,[[12,8,10],[296,0,148],[280,44,162],[17504,344,8924]]);
const pairs=[];
for(let e=0;e<=10;e+=2)if((50*e+335)%15===0)pairs.push([e,(50*e+335)/15]);
assert.deepEqual(pairs,[[2,29],[8,49]]);
assert.equal((29-1)%8,4);
const rank=b=>{
 const rows=[...b];let i=0;
 for(let j=0;j<rows.length;j++){
  const k=rows.findIndex((x,t)=>t>=i&&Boolean(x&(1<<j)));
  if(k<0)continue;
  [rows[i],rows[k]]=[rows[k],rows[i]];
  for(let t=i+1;t<rows.length;t++)if(rows[t]&(1<<j))rows[t]^=rows[i];
  i++;
 }
 return i;
};
const Sp=d=>range(d).reduce((z,j)=>z*(2**(2*j+2)-1),2**(d*d));
for(const n of [2,4,6]){
 const E=e(n),all=(1<<n)-1,freq=Array(n+1).fill(0);let stars=0;
 for(let m=0;m<(1<<E.length);m++){
  const b=Array(n).fill(0);
  E.forEach(([i,j],k)=>{if(m&(1<<k)){b[i]|=1<<j;b[j]|=1<<i;}});
  if(b.some(x=>{let y=x;for(let j=0;j<n;j++)if(x&(1<<j))y^=b[j];return y!==all;}))continue;
  freq[rank(b)]++;
  if(b.some((x,i)=>x===(all^(1<<i)))&&E.filter((_,j)=>m&(1<<j)).length===n-1) stars++;
 }
 for(let r=2;r<=n;r+=2)assert.equal(freq[r],2**(n-r)*Sp((n-2)/2)/Sp((n-r)/2)/Sp((r-2)/2));
 if(n===6){assert.deepEqual(freq,[0,0,16,0,80,0,1]);assert.equal(stars,6);}
}
console.log("All exact checks passed.");
