function check(m,F,degs){
 const Q=1<<m;
 function mul(a,b){let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&Q)a^=F;}return z;}
 function pow(a,n){let z=1;for(;n;n>>=1){if(n&1)z=mul(z,a);a=mul(a,a);}return z;}
 function get(d){for(let a=2;a<Q;a++){if(pow(a,1<<d)!==a)continue;let b=pow(a,2),s=1;while(b!==a){b=pow(b,2);s++;}if(s===d)return a;}throw Error("no generator");}
 function rank(A){
  let t=0;const a=A.map(a=>a.slice());for(let j=0;j<(a[0]?.length||0);j++){
   const i=a.findIndex((r,k)=>k>=t&&r[j]);if(i<0)continue;[a[i],a[t]]=[a[t],a[i]];
   const u=pow(a[t][j],Q-2);for(let k=t+1;k<a.length;k++)if(a[k][j]){
    const w=mul(a[k][j],u);for(let z=j;z<a[k].length;z++)a[k][z]^=mul(w,a[t][z]);
   }t++;
  }return t;
 }
 const x=degs.map(get), A=1<<degs.length;let tests=0;
 for(let d=1;d<=m;d++)if(m%d===0){
  let f=0;degs.forEach((a,i)=>{if(d%a===0)f|=1<<i;});
  for(let mask=1;mask<1<<A;mask++){
   const pts=Array.from({length:A},(_,i)=>i).filter(a=>mask>>a&1);
   const vals=pts.map(a=>x.reduce((z,b,i)=>a>>i&1?mul(z,b):z,1));
   const group=new Map();for(const a of pts){const k=a&~f;group.set(k,1+(group.get(k)||0));}
   const s=group.size,bank=[];
   for(let j=0;j<=Math.min(s,m/d);j++){
    const r=rank(bank);if(r!==j)throw Error(["rank",m,d,mask,j,r,s]);
    for(let y=0;y<1<<pts.length;y++){
     const v=pts.map((a,i)=>y>>i&1);
     const expect=j<s?!y:pts.every((a,i)=>!v[i]||group.get(a&~f)===1);
     if((rank([...bank,v])===r)!==expect)throw Error(["survivor",m,d,mask,j,y]);
     tests++;
    }
    bank.push(vals.map(v=>pow(v,1<<(d*j))));
   }
  }
 }
 return tests;
}
console.log(check(6,67,[2,3])+check(12,4179,[3,4]));
