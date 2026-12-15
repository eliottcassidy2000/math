
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
const P=Array.from({length:188579-188491+1},(_,i)=>188491+i).filter(prime);
const expected=[188491,188519,188527,188533,188563,188579];
if(P.join()!=expected.join())throw Error("not consecutive");
const g=P.slice(1).map((x,i)=>(x-P[i])/2);let r=g,seen=new Set();
while(r.length>1){r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));for(const x of r){if(!x||seen.has(x))throw Error("adjacent collision");seen.add(x);}}
if(g[0]-g[2]!==11||g[3]-g[1]!==11||2*P[2]-P[0]-P[4])throw Error("missing longer tie");
const T=h=>h*(h+1)/2;let cases=0;
for(let h=0;h<=20;h++)for(let a=1;a<=12;a++)for(let b=1;b<=12;b++)for(let c=1;c<=3;c++){
 const g=[a,b,c],x=[0,a,a+b,a+b+c];
 const len=q=>new Set(x.flatMap(i=>Array.from({length:q},(_,j)=>i+j))).size;
 let B=0;for(let q=1;q<=h;q++)B+=len(q);
 if(B!==4*T(h)-g.reduce((s,t)=>s+T(Math.max(h-t,0)),0))throw Error("bad cone count");
 if(len(h+2)!==h+2+g.reduce((s,t)=>s+Math.min(h+2,t),0))throw Error("bad prime support");
 cases++;
}
console.log(JSON.stringify({P,adjacent:[...seen].sort((x,y)=>x-y),cases}));