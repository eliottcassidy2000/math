function vectors(p,r){
 const a=[];for(let i=1;i<p**r;i++){let t=i;const v=Array.from({length:r},()=>{const z=t%p;t=Math.floor(t/p);return z});if(v.find(x=>x)!==1)continue;a.push(v)}return a}
const dot=(u,v,p)=>u.reduce((s,z,i)=>s+z*v[i],0)%p;
const check=[];
for(const p of [2,3,5,7])for(let r=2;r<=5;r++){
 const P=vectors(p,r);
 for(let a=1;a<=r;a++){
  const w=r-a+1, m=p**(r-a), c=a===r?[[P[0],1]]:P.filter(v=>v.slice(w).every(z=>z===0)).map(v=>[v,Number(v[0]===0)-Number(v[1]===0)]).filter(([,x])=>x);
  if(c.length!==(a===r?1:2*p**(r-1-a)))throw Error("wrong witness support");
  const D=c.reduce((s,[,x])=>s+x,0);if(D%m)throw Error("identity Fourier coefficient");
  for(const H of P){const M=c.reduce((s,[v,x])=>s+(dot(v,H,p)===0?x:0),0);if((p*M-D)%m)throw Error("Fourier integrality")}
  check.push([p,r,a,c.length]);
 }}
function rank4(k){
 const P=Array.from({length:15},(_,i)=>i+1);let flats=new Set([0]);
 for(let d=0;d<=k;d++){const next=new Set();for(const S of flats)for(const v of P)if(!(S>>(v-1)&1)){
  let T=S|(1<<(v-1));for(const u of P)if(S>>(u-1)&1)T|=1<<((u^v)-1);next.add(T)
 }flats=next}
 let min=16,n=0;const w=x=>x.toString(2).replaceAll("0","").length;
 for(let u=1;u<1<<15;u++)if([...flats].every(F=>!(w(F&u)%2))){const a=w(u);if(a<min){min=a;n=0}if(a===min)n++}
 return [min,n]
}
const b=[1,2,3].map(rank4);if(JSON.stringify(b)!=="[[8,15],[4,105],[2,105]]")throw Error("binary rank-four census "+JSON.stringify(b));
console.log(JSON.stringify({verifiedIntegralWitnesses:check.length,binaryRankFour:b}));
