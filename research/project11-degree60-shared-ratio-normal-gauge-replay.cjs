const assert=require('node:assert/strict');
const mod=(x,m)=>((x%m)+m)%m, V=(...v)=>Array.from({length:5},(_,i)=>v[i]||0), add=(x,y,m=25)=>x.map((v,i)=>mod(v+y[i],m)), mul=(x,y,m=25)=>{
 const a=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)a[i+j]+=x[i]*y[j];for(let i=8;i>=5;i--){a[i-5]+=a[i];a[i-4]+=a[i];}return a.slice(0,5).map(x=>mod(x,m));
}, scale=(a,c,m=25)=>a.map(x=>mod(c*x,m)),
 ev=(a,x,m=25)=>a.slice().reverse().reduce((b,c)=>add(mul(b,x,m),V(c),m),V()),
 eq=(a,b)=>a.every((x,i)=>x===b[i]),
 tr=a=>{let s=V();for(let j=0;j<5;j++)s=add(s,ev(a,V(j,1),5),5);return s;};


function evalK(k,j=0,t0=0){
const M=5**k,Y=V(0,1);if(Array.isArray(t0)){for(let i=0;i<5;i++)Y[i]+=5*t0[i];}else Y[j]+=5*t0;
let w=2;for(let d=5;d<M;d*=5){for(let h=0;h<5;h++)if(((w+h*d)**2+1)%(5*d)===0){w+=h*d;break;}}
let S=V(1,1);for(let i=1;i<k;i++){let a=V(1);for(let j=0;j<5;j++)a=mul(a,S,M);a=add(a,scale(add(S,V(1),M),-1,M),M);S=add(S,a,M);}
const S2=ev(S,S,M),D=add(ev(Y,S,M),scale(Y,-1,M),M),t=add(V(1),scale(D,-1,M),M);let inv=V(1),c=V(1);for(let i=1;i<k;i++){c=mul(c,t,M);inv=add(inv,c,M);}
const r=mul(add(ev(Y,S2,M),scale(Y,-1,M),M),inv,M);
const A=Array.from({length:5},(_,i)=>{let v=V();v[i]=1;return add(add(scale(ev(v,S2,M),-w,M),scale(mul(r,ev(v,S,M),M),-w,M),M),mul(add(r,V(-1),M),v,M),M);});
function det(mask=0){if(mask===31)return 1n;let d=0n,j=0;const row=mask.toString(2).replace(/0/g,'').length;for(let i=0;i<5;i++)if(!(mask>>i&1)){d+=BigInt(A[i][row]*(j++%2?-1:1))*det(mask|(1<<i));}return d;}
return {k,w,A,r,det:Number((det()%BigInt(M)+BigInt(M))%BigInt(M))};
}




for(const m of [2,3]){
 const Q=5**(m-1), vals=new Set();
 let now=0,next=0;
 for(let i=0;i<Q;i++)for(let j=0;j<Q;j++)for(let t=0;t<Q;t++){
    const u=[0,0,i,t,j],before=evalK(m,0,u),key=String(before.r);
    if(vals.has(key))throw Error("collision "+u);
    vals.add(key);
    if(before.det===0){
      now++;if(evalK(m+1,0,u).det===0)next++;
    }
 }
 assert.equal(now,5*Q*Q);assert.equal(next,Q*Q);
 console.log({m,normalizedRatios:vals.size,finiteLineRatios:now,nextImage:next});
}
