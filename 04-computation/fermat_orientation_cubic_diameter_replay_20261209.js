'use strict';
function ok(x){if(!x)throw Error("replay failed");}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function mod(x,m){return (x%m+m)%m}
function inv(a,m){let [x,y,p,q]=[a,m,1n,0n];while(y){let d=x/y;[x,y,p,q]=[y,x%y,q,p-d*q]}if(x!==1n)throw Error('nonunit');return mod(p,m)}
function halves(a,b){
 const H=a*a+b*b,r=mod(a*inv(b,H),H), J=inv(2n,H);
 const f=z=>{let x=mod(z,H);return x<H-x?x:H-x};
 return [a,b,H,r,f((1n+r)*J),f((1n-r)*J)];
}
function bfs(V,adj){
 const D=Array(V).fill(-1),P=Array(V).fill(-1),Q=[0];D[0]=0;
 for(const u of Q)for(const v of adj(u))if(D[v]<0){D[v]=D[u]+1;P[v]=u;Q.push(v);}
 ok(Q.length===V);
 let g=Infinity;
 for(const u of Q)for(const v of adj(u))if(P[u]!==v&&P[v]!==u)g=Math.min(g,D[u]+D[v]+1);
 return {D,g,d:Math.max(...D)};
}
let tests=0;
for(let a=2;a<=35;a++)for(let b=1;b<a;b++)if((a+b)%2&&gcd(a,b)===1){
 const H=a*a+b*b,r=Number(halves(BigInt(a),BigInt(b))[3]);
 ok((r*r+1)%H===0);
 const S=(x,y)=>(x+y+H)%H;
 const C=bfs(H,x=>[S(x,1),S(x,-1),S(x,r),S(x,-r)]);
 const G=bfs(2*H,x=>x<H?[S(x,1),S(x,-1),x+H]:[H+S(x-H,r),H+S(x-H,-r),x-H]);
 ok(C.d===a-1&&G.d===(a===2?2:a+1));
 ok(G.g===(H===5?5:[13,17].includes(H)?7:8));
 for(let x=0;x<H;x++){
  ok(G.D[x+H]===1+C.D[x]);
  ok(G.D[x]===Math.min(x,H-x,2+C.D[x]));
 }
 tests++;
}
const strata=[[2n,1n],[4n,1n],[16n,1n],[256n,1n],[65536n,1n],[62264n,20449n],[8n,1n],[7n,4n]].map(([a,b])=>{
 const [_,v,H,r,m,n]=halves(a,b);
 ok(mod(r*r+1n,H)===0n);
 if(a>=3n)ok(m>a||n>a);
 return {a:String(a),b:String(v),H:String(H),r:String(r),diameter:String(a===2n?2n:a+1n)};
});
const fermat=Array.from({length:5},(_,i)=>1n+(1n<<(1n<<BigInt(i))));
for(const p of fermat)for(let d=2n;d*d<=p;d++)ok(p%d!==0n);
for(let k=0;k<32;k++){
 let p=1n,S=new Set([0]);
 fermat.forEach((f,i)=>{if((k>>i)&1){p*=f;for(const j of [...S])S.add(j+(1<<i));}});
 let exact=1n;
 for(let i=1;i<=k;i++){exact=exact*BigInt(k-i+1)/BigInt(i);ok(S.has(i)===(exact%2n===1n));}
 ok([...S].reduce((s,x)=>s+(1n<<BigInt(x)),0n)===p);
}
if(typeof console!=="undefined")console.log(JSON.stringify({tests,strata},null,2));
