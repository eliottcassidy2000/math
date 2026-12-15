const mod=(x,p)=>(x%p+p)%p;
const inv=(v,p)=>{for(let x=1;x<p;x++)if(mod(x*v,p)===1)return x;throw Error("inv")};
function rnk(a,p){a=a.map(x=>x.slice());let r=0;for(let j=0;j<(a[0]?.length||0)&&r<a.length;j++){
 let h=a.findIndex((x,i)=>i>=r&&x[j]);if(h<0)continue;
 [a[r],a[h]]=[a[h],a[r]];const u=inv(a[r][j],p);
 for(let i=r+1;i<a.length;i++){const c=mod(u*a[i][j],p);for(let k=j;k<a[i].length;k++)a[i][k]=mod(a[i][k]-c*a[r][k],p)}
 r++;
}return r}
function rr(mask,W,r,p){if(!r||W===1)return r*Number(!!mask);
 const L=W/p,q=Math.floor(r/L),s=r%L;let T=0,l=0;
 for(let i=0;i<L;i++){let n=0;for(let v=0;v<p;v++)n+=(mask>>(i+v*L))&1;l+=Math.min(q,n);if(n>q)T|=1<<i}
 return l+rr(T,L,s,p);
}
function choose(w,r,p){
 if(!r)return [];
 if(w.length===1)return [0];
 const L=w.length/p,q=Math.floor(r/L),s=r%L,pre=[],groups=[];
 for(let i=0;i<L;i++){
 const ids=Array.from({length:p},(_,v)=>i+v*L).sort((j,k)=>w[j]-w[k]);groups.push(ids);
 pre.push(...ids.slice(0,q));
 }
 const t=choose(groups.map(a=>w[a[q]]??Infinity),s,p);
 return pre.concat(t.map(i=>groups[i][q]));
}
let checks=0,bases=0,crtChecks=0;
for(const [p,W] of [[2,8],[2,16],[3,9],[5,5],[7,7]]){
 const A=Array.from({length:W},(_,i)=>{let a=Array(W).fill(0);a[0]=1;for(let j=0;j<i;j++)for(let l=j+1;l>0;l--)a[l]=(a[l]+a[l-1])%p;return a;});
 const w=A.map((_,i)=>(17*i**3+8*i+7)%29);
 for(let r=0;r<=W;r++){let min=Infinity;
   for(let m=0;m<(1<<W);m++){
     if(W===16&&r!==0&&r!==W&&(m%83!==0))continue;
     const z=A.filter((_,i)=>(m>>i)&1).map(x=>x.slice(0,r)),g=rnk(z,p);
     if(g!==rr(m,W,r,p))throw Error("rank");
     if(g===r)min=Math.min(min,w.reduce((a,b,i)=>a+(((m>>i)&1)?b:0),0));checks++;
   }
   const J=choose(w,r,p);
   if(J.length!==r||rnk(J.map(i=>A[i].slice(0,r)),p)!==r)throw Error("basis");
   if(W<16||r===0||r===W){if(J.reduce((s,i)=>s+w[i],0)!==min)throw Error("cost");bases++;}
 }
}
const U=[4,3,5], C=t=>{for(let s=0;s<60;s++)if(t.every((v,i)=>s%U[i]===v))return s;throw Error("CRT")};
const E=Array.from({length:8},(_,i)=>[(i>>2)&1,(i>>1)&1,i&1]);
const Z=[];U.forEach((w,i)=>{for(let v=2;v<w;v++){const a=[2,2,2];a[i]=v;Z.push(C(a));}});
const covered=read=>U.every(w=>new Set(read.map(z=>z%w)).size===w);
for(let m=0;m<256;m++){
 const F=E.filter((_,i)=>(m>>i)&1);let match=false,buy=false;
 for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
  if(F[i].every((v,k)=>v!==F[j][k]))match=true;
  if(covered(Z.concat([C(F[i]),C(F[j])])))buy=true;
 }
 if(match!==buy)throw Error("hardness encoding");
 crtChecks++;
}

console.log({checks,bases,crtChecks});
