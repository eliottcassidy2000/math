// Exact neutral norm-bank trace control using only the relative field E=F_(p^4).
'use strict';
function det(a){
    return a.length===1?a[0][0]:a[0].reduce((s,x,i)=>s+(-1)**i*x*det(a.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
}
for(let mask=0;mask<8;mask++){
    const u=[1,...[0,1,2].map(i=>mask>>i&1?-1:1)];
    const M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i>=j?u[i-j]:-u[i-j+4]));
    if(det(M)!==8)throw Error('negacyclic signed determinant');
}
for(const p of [3,5,7,11,13]){
 const q=p**4,mod=a=>(a%p+p)%p,zero=[0,0,0,0],one=[1,0,0,0],x=[0,1,0,0];
 const digits=n=>[0,1,2,3].map(i=>Math.floor(n/p**i)%p);
 const pack=a=>a.reduceRight((s,v)=>s*p+v,0), plus=(a,b)=>a.map((v,i)=>mod(v+b[i]));
 function mul(a,b,F){
   const c=Array(7).fill(0);
   for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);
   for(let k=6;k>=4;k--)for(let j=0;j<4;j++)c[k-4+j]=mod(c[k-4+j]-c[k]*F[j]);
   return c.slice(0,4);
 }
 function power(a,n,F){
   let b=one;for(;n;n=Math.floor(n/2),a=mul(a,a,F))if(n%2)b=mul(b,a,F);
   return b;
 }
 function pgcd(a,b){
   const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
   a=trim(a.slice());b=trim(b.slice());
   while(b.length){
      let u=1;while(u*b.at(-1)%p!==1)u++;
      while(a.length>=b.length){const c=mod(u*a.at(-1)),d=a.length-b.length;
          for(let i=0;i<b.length;i++)a[d+i]=mod(a[d+i]-c*b[i]);trim(a)}
      [a,b]=[b,a];
   }
   return a.length-1;
 }
 let F;
 for(let j=1;j<q;j++){
    const f=digits(j);if(!f[0])continue;
    const t=plus(power(x,p*p,f),[0,p-1,0,0]);
    if(pgcd([...f,1],t)===0){F=f;break}
 }
 if(!F)throw Error('no irreducible quartic');
 const tr=a=>{let v=zero;for(let i=0;i<4;i++){v=plus(v,a);a=power(a,p,F)}return pack(v)};
 const squares=new Uint8Array(q);for(let k=1;k<q;k++)squares[pack(mul(digits(k),digits(k),F))]=1;
 const singular=new Uint8Array(q), reciprocal=[];
 let goodSquareRoots=0;
 for(let k=1;k<q;k++){
     const a=digits(k),b=power(a,p,F),c=power(b,p,F),d=power(c,p,F);
     const split=Array.from({length:8},(_,mask)=>[b,c,d].reduce((v,x,i)=>plus(v,x.map(y=>(mask>>i&1)?mod(-y):y)),a)).some(u=>pack(u)===0);
     if(split)singular[pack(mul(a,a,F))]=1;else goodSquareRoots++;
     if(tr(a)===0&&a.find(v=>v!==0)===1)reciprocal.push(power(a,q-2,F));
 }
 if(goodSquareRoots!==(p-1)**2*(p*p-1))throw Error('square-root decomposition');
 let badGauges=0,nodeLow=0,nodeHigh=0;
 for(let k=1;k<q;k++){
     const a=digits(k);if(a.find(v=>v!==0)!==1)continue;
     if(singular[k])badGauges++;
     if(p<=7){
         const z=reciprocal.filter(x=>tr(mul(a,x,F))===0).length;
         if(!singular[k]){
             if((z-p-1)**2>4*p)throw Error('smooth cubic count');
         }else if(pack(power(a,p*p,F))===k){
             const target=k===1?p+2:pack(power(a,(p*p-1)/2,F))===1?2*p+2:2*p;
             if(z!==target)throw Error('singular subfield trace');
         }else if(z===p)nodeLow++;
         else if(z===p+2)nodeHigh++;
         else throw Error('nodal count');
     }
 }
 if(p<=7&&(nodeLow!==(p*p-1)/2||nodeHigh!==nodeLow))throw Error('nodal classes');
 if(badGauges!==p*(p+1))throw Error('singular gauge census');
 let joint=0,classes=[0,0];
 const census=Array(p).fill(0);
 for(let k=0;k<q;k++){
    const a=digits(k),c=tr(a);if(c>=p)throw Error('trace outside base field');
    if(k&&c===0&&tr(power(a,q-2,F))===0){
      const b=power(a,p*p,F);
      if(pack(plus(a,b))===0)classes[0]++;
      else if(pack(b)===k&&pack(plus(a,power(a,p,F)))===0)classes[1]++;
      else throw Error('antispace classification');
      joint++;
    }
    const a2=mul(a,a,F);
    for(let v=1;v<p;v++){
       const z=pack(plus(a2,[mod(-4*v),0,0,0]));
       census[c]+=z===0?1:squares[z]?0:2;
    }
 }
 if(joint!==(p*p-1)+(p-1)||classes[0]!==p*p-1||classes[1]!==p-1||
    census[0]!==(p-1)*(p**3-p+1)||census.slice(1).some(v=>v!==p**4-p**3+p))
    throw Error('trace census');
 console.log(JSON.stringify({p,F,joint,classes,badGauges,nodeLow,nodeHigh,zero:census[0],eachNonzero:census[1]}));
}
