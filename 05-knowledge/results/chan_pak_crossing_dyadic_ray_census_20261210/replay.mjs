const pow=(b,e,m)=>{let r=1;for(;e;e>>=1,b=b*b%m)if(e&1)r=r*b%m;return r;};
function period(b,m){let x=b%m,k=1;while(x!==1){x=x*b%m;k++;}return k;}
for(let a=1;a<=10;a++){
 const M=1<<a, got=new Set();
 for(let u=1;u<=a+15;u++)for(let m=1;m<=a+15;m++)for(let l=1;l<=a+15;l++){
  if(Math.max(u,m,l)<a)continue;
  const G=(pow(2,u+m+1,M)+pow(2,u+l+1,M)+pow(2,m+l+1,M)*pow(3,u,M))%M;
  if(G)got.add(G);
 }
 const want=new Set();
 for(let v=3;v<a;v++){let q=1<<(a-v),k=period(3,q);for(let i=0;i<k;i++)want.add((1<<v)*pow(3,i,q));}
 if([...got].some(r=>!want.has(r)))throw Error("not a dyadic ray");
 if(a<=7&&(got.size!==want.size))throw Error("missed infinite class");
 if(a===6)console.log([...got].sort((x,y)=>x-y));
}
function group(b,m){const A=new Set([1]);for(let x=b%m;x!==1;x=x*b%m)A.add(x);return A;}
for(const p of [17,41])for(let a=1;a<=2;a++){
 const M=p**a,H=group(2,M),H2=group(4,M),U=group(3,M),B=new Set();
 for(const w of U)for(const x of H2)B.add(M-w*x%M);
 for(let t=0;t<M;t++)if(t%p===0){if(!H.has((2*M-2-t)%M))throw Error("bad nonunit");B.add(t);}
 if(B.size!==M)throw Error("odd prime-power miss");
}
console.log("dyadic and odd ray controls passed");
