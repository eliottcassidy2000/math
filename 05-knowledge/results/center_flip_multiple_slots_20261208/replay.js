function relations(qs,maxL,cap=2e6){
 const Q=qs.map(q=>BigInt(q*q)), bin=[];
 for(let j=0;j<=maxL;j++){bin[j]=[1n];for(let k=1;k<=j;k++)bin[j][k]=(bin[j-1]?.[k-1]??0n)+(bin[j-1]?.[k]??0n);}
 const out=[];let nodes=0;
 for(let L=3;L<=maxL;L+=2){
  const K=(L-1)/2;if(!Q.every(q=>[0n,1n,-1n].some(e=>(BigInt(L)+e)%q===0n)))continue;
  const d=Array(L+1).fill(0n);
  function rec(k,c){
    if(++nodes>cap)throw Error('node cap');
    if(k<0){if(c.every(x=>x===0n))out.push(d.map(Number));return;}
    let b=0n;for(let j=2*k+2;j<=L;j++)b+=d[j]*bin[j][2*k];
    for(let o=k===K?1n:-1n;o<=1n;o++)for(let e=-1n;e<=1n;e++){
      const v=b+e+BigInt(2*k+1)*o;
      const c2=c.map(x=>x+v);
      if(k===0?!c2.every(x=>x===0n):!c2.every((x,i)=>x%Q[i]===0n))continue;
      d[2*k]=e;d[2*k+1]=o;
      rec(k-1,k===0?c2:c2.map((x,i)=>x/Q[i]));
    }
  }
  rec(K,Q.map(()=>0n));
 }
 return {out,nodes};
}
const ok=(x,m)=>{if(!x)throw Error(m);};
const h=d=>2n*d.reduce((s,x,i)=>s+BigInt(x)*(i===0?1n:2n**BigInt(i-1)),0n);
const values=relations([2],9).out;
const changes=n=>[...new Set(values.filter(d=>d.length===n+1).map(h))].sort((a,b)=>Number(a-b)).join(',');
ok(changes(5)==='12','radius five');
ok(changes(9)==='156,162,168,174','radius nine');
for(const qs of [[3],[2,3]]){
 const ans=relations(qs,1001);
 ok(!ans.out.length,'frozen reading found');console.log(qs,ans.nodes);
}
function readings(w){
 const N=BigInt(w.length+1);let H=1n,P2=2n**N;
 for(let i=0;i<w.length;i++) for(let j=i+1;j<w.length;j++) if(w[i]==='A'&&w[j]==='B'){
  const g=BigInt(j-i-1);
  H+=g===0n?2n:2n**g;P2+=(3n**g+1n)*2n**(N-2n-g);
 }
 return [H,P2];
}
const a=readings('ABAABABBBABBAABAAABAABB');
const b=readings('ABAABABBBABAAABAAABAABB');
ok(a[0]===4629821n&&b[0]===4629983n&&a[1]===77462747984n&&b[1]===a[1],'physical 162');
for(let j=1;j<=30;j++){
 const v='BAAAAABBBABAB',w='BAAAAAABBABAB', p='A'.repeat(j),q='B'.repeat(j),x=2n**BigInt(j);
 const a=readings(p+v+q),b=readings(p+w+q);
 ok(a[0]===8192n*x*x-6837n*x+1353n&&b[0]===a[0]+12n&&b[1]===a[1],'quadratic plateau');
}
console.log('All checks passed.');
