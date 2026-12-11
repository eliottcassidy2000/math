const binom=(n,k)=>{let a=1n;for(let r=1;r<=k;r++)a=a*BigInt(n-r+1)/BigInt(r);return a;};
const max=(a,b)=>a>b?a:b;
function law(n,mean,e){return Array.from({length:Math.floor((n-e)/2)+1},(_,j)=>{
 const h=e+2*j;return binom(n,h)*BigInt(mean)**BigInt(h)*BigInt(n-mean)**BigInt(n-h);});
}
function ceiling(a,b){return (a+b-1n)/b;}
function families(d,L){
 const all=[];
 function go(start,rem,roots){if(!rem){all.push(roots);return;}
 for(let i=start;i<=L-2;i++)go(i+2,rem-1,roots.concat(i,i+1));}
 go(d%2?0:1,Math.floor((d-1)/2),d%2?[]:[0]);return all;
}
function cap(w,d){let b=BigInt(d);
 for(let L=d;L<w.length;L++){
   for(const F of families(d,L)){
     let a=0n,c=0n;
     for(let i=0;i<w.length;i++){
       let q=F.reduce((s,j)=>s*BigInt(i-j),1n);
       if(q<0n)throw Error('facet');
       c+=w[i]*q;a+=BigInt(i)*w[i]*q;
     }
     if(c)b=max(b,ceiling(a,c));
   }
   if(b<=BigInt(L))return L;
 }
 throw Error('cap');
}
// Exact independent membership by enumerating all simplex supports.
function brute(w,d,L){
 const mu=Array.from({length:d+1},(_,r)=>w.reduce((s,x,j)=>s+x*BigInt(j)**BigInt(r),0n));
 function walk(start,J){
   if(J.length===d+1){
     return J.every(i=>{
       let p=[1n],D=1n;
       for(const j of J)if(i!==j){
          p=Array.from({length:p.length+1},(_,r)=>(p[r-1]??0n)-BigInt(j)*(p[r]??0n));
          D*=BigInt(i-j);
       }
       return (p.reduce((s,x,j)=>s+x*mu[j],0n)*D)>=0n;
     });
   }
   for(let i=start;i<=L-(d-J.length);i++)if(walk(i+1,J.concat(i)))return true;
   return false;
 }
 return walk(0,[]);
}
let check=0;
for(const n of [16,24,40,56])for(const m of [1,2,3,5,7])for(let e=0;e<=1;e++)for(let d=1;d<=6;d++){
 const w=law(n,m,e),U=cap(w,d);
 if(!brute(w,d,U)||(U>d&&brute(w,d,U-1)))throw Error([n,m,e,d,U]);
 check++;
 if(n===40&&d<=4&&m<=5)console.log({m,e,d,cap:e+2*U});
}
console.log({check});
