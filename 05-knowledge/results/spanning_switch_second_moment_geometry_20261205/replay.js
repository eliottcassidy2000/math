function check(t){if(!t)throw Error("failed");}
function factorial(n){let x=1;while(n>1)x*=n--;return x;}
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];}
function bits(n){return Array.from({length:n},(_,i)=>i);}
function edge(i,j){if(i>j)[i,j]=[j,i];return j*(j-1)/2+i;}
function sign(A,i,j){return ((A>>edge(i,j))&1?-1:1)*(i<j?1:-1);}
function gsign(A,i,j,g){return sign(A,i,j)*(((g>>i)^(g>>j))&1?-1:1);}
function h(A,P,g){let v=0;for(const x of P)if(x.slice(1).every((i,j)=>gsign(A,x[j],i,g)===1))v++;return v;}
function repair(A,order){
 let g=0,b=0;
 for(let i=1;i<order.length;i++){b^=+(sign(A,order[i-1],order[i])===-1);g|=b<<order[i];}
 return g&1?g^((1<<order.length)-1):g;
}
for(let n=3;n<=5;n++){
 const V=bits(n), P=perms(V), C=perms(V.slice(1)).map(p=>[0,...p]), M=1<<(n-1), d=(n-1)*(n-2)/2, seen=new Map();
 for(let A=0;A<(1<<(n*(n-1)/2));A++){
  if(V.slice(1).some(i=>A>>edge(0,i)&1))continue;
  const H=Array.from({length:M},(_,q)=>h(A,P,2*q));check(H.reduce((s,x)=>s+x,0)===factorial(n));
  for(let S=0;S<(1<<n);S++){
   const pop=x=>x.toString(2).replace(/0/g,"").length;
   if(pop(S)%2)continue;
   const walsh=H.reduce((s,x,i)=>s+x*(pop(S&(2*i))%2?-1:1),0);let sum=0;
   for(const p of P){let inRun=0,product=1,bad=false;
    for(let i=0;i<n;i++){inRun^=S>>p[i]&1;if(i===n-1)break;
     if(inRun)product*=sign(A,p[i],p[i+1]);else if(i>0&&((S>>p[i])&1)){let l=1;for(let j=i-1;j>=0&&!(S>>p[j]&1);j--)l++;if(l%2)bad=true;}
    }
    if((S>>p.at(-1))&1){let l=1;for(let j=n-2;j>=0&&!(S>>p[j]&1);j--)l++;if(l%2)bad=true;}
    if(!bad)sum+=product;
   }
   check(walsh===sum);if(pop(S)>2*Math.floor(n/3))check(walsh===0);
  }
  for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){
   const tail=V.filter(v=>v!==0&&v!==i&&v!==j), a=[0,i,j,...tail], b=[i,0,j,...tail];
   check((repair(A,a)===(repair(A,b)^(1<<i)))===(sign(A,i,j)===1));
  }
  let key="";
  for(let c of C){let s=c.reduce((z,v,i)=>z*sign(A,v,c[(i+1)%n]),1),G=new Set();
   for(let i=0;i<n;i++)G.add(repair(A,c.slice(i).concat(c.slice(0,i))));
   check(G.size===(s===1?1:n));key+=s===1?"+":"-";
  }
  seen.set(key,(seen.get(key)||0)+1);
 }
 check(seen.size===(1<<(d-(n%2?0:1))));
 check([...seen.values()].every(x=>x===(n%2?1:2)));
 console.log("n",n,"distinct spanning second-moment signatures",seen.size);
}