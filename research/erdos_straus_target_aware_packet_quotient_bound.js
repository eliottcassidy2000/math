const M=12000;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const fac=x=>{const f=[];for(let d=2;d*d<=x;d++)while(x%d===0){f.push(d);x/=d}if(x>1)f.push(x);return f};
const mod=(x,m)=>(x%m+m)%m;
function gate(A,L,w){
 const N=1<<A.length,b=new Int16Array(2*N);b.fill(-100);b[0]=0;
 let P=[];for(let i=1;i<N;i++){
 let ix=[];for(let j=0;j<A.length;j++)if(i>>j&1)ix.push(j);
 if(ix.length>w)continue;
 let S=[new Set([0]),new Set()];
 for(const j of ix){const a=A[j],e=a&1;let T=S.map(z=>new Set(z));
 for(let t=0;t<2;t++)for(const u of S[t]){T[t^e].add(mod(u+a,L));T[t^e].add(mod(u-a,L));}S=T;}
 P.push([i,S.map(z=>z.size-1)]);
 }
 for(let i=1;i<N;i++){let low=i&-i;
 for(const [m,S] of P)if((m&low)&&(m&i)===m)for(let t=0;t<2;t++)for(let e=0;e<2;e++)if(S[e]>=0)b[2*i+t]=Math.max(b[2*i+t],S[e]+b[2*(i^m)+(t^e)]);}
 return [b[2*N-2],b[2*N-1]];
}
const set=[7,11,23,47,59,83,107,167,179,191,227,263,347];
let ex={},count={};
for(const q of set){let L=(q-1)/2;const a=Array(q).fill(-1);
 for(let r=2;r<q;r++){let v=1,j=0;do{a[v]=j++;v=v*r%q;}while(v!==1);if(j===q-1)break;}
 for(let x=2;x<=M;x++){let p=4*x-q;if(p<3||x%q===0||x%p===0||!prime(p))continue;
 const F=fac(x),A=F.map(y=>a[y%q]).filter(y=>y!==0);
 if(A.length>7||A.includes(L))continue;
 const tt=a[mod(-p,q)],par=tt&1,u=tt%L;
 if(!u)continue;
 const scores=gate(A,L,3);
 const old=scores[0]>=L-1||scores[1]>=L-1;
 if(old||scores[par]<L-2-Number(par))continue;
 let reach=new Set([0]);for(const b of A){let t=new Set(reach);for(const z of reach){t.add(mod(z+b,2*L));t.add(mod(z-b,2*L));}reach=t;}
 if(!reach.has(tt)&&!reach.has(L))throw Error("false");
 const sig=[par,scores[par],L].join(), k=par===1&&scores[par]===L-3?"union":par===0?"even":"odd";
 count[k]=(count[k]||0)+1;
 const f={p,x,q,L,F,A,tt,par,u,scores,hitI:reach.has(L),hitII:reach.has(tt)};
 if(!ex[k]||p%840===1&&ex[k].p%840!==1)ex[k]=f;
 if(!f.hitI&&!ex[k+"OnlyII"])ex[k+"OnlyII"]=f;
 }
}
console.log({ex,count});