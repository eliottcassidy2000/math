function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function lcm(a,b){return a/gcd(a,b)*b}
function val(x,p){x=Math.abs(x);if(!x)throw Error("distinct");let k=0;while(x%p===0){x/=p;k++}return k}
function profile(a,r,p,checkMoment=true){
 let n=a.length,R=r.reduce(lcm,1),k=0,V=a.map((x,i)=>a.map((y,j)=>{if(i===j)return Infinity;let z=val(x-y,p);k=Math.max(k,z);return z;}));
 function E(i,t){let s=-R*t;for(let j=0;j<n;j++){let z=Math.min(t,V[i][j]);if(z>=r[j])s+=R/r[j]*(r[j]-1)*z;}return s}
 let best=0,branch=0,bank=0,where=null;
 for(let i=0;i<n;i++){
  for(let t=0;t<=k+Math.max(...r)+1;t++)best=Math.max(best,E(i,t));
  for(let j=0;j<n;j++)if(i!==j){branch=Math.max(branch,E(i,V[i][j]));if(E(i,V[i][j])>bank){bank=E(i,V[i][j]);where=[i,V[i][j],"edge"]}}
  for(let t of r)if(E(i,t)>bank){bank=E(i,t);where=[i,t,"threshold"];}
 }
 if(bank!==best)throw Error("bank");
 if(checkMoment){
 let m=p**(k+1),J=0;for(let x=0;x<m;x++){let w=1;for(let j=0;j<n;j++){let z=((x-a[j])%m+m)%m,t=z?val(z,p):k+1,b=(r[j]-1)/r[j],q=p**(-1/r[j]);if(t===k+1)w*=t>=r[j]?p**(b*t)*(1-1/p)/(1-q):1-p**(t-r[j])+(1-1/p)*p**(t-1)/(1-q);else if(t>=r[j])w*=p**(b*t);}J+=w;}
 J/=m;let P=p**(best/R),upper=n*(k+Math.max(...r)+1+1/(1-p**(-1/Math.max(...r))))*P+1;if(J<P*(1-1e-9)||J>upper*(1+1e-9))throw Error(JSON.stringify({a,r,p,J,P,upper}));
 }
 return {R,best,branch,where,k};
}
let count=0,activation=0;
for(let p of [2,3,5,7])for(let n=2;n<=8;n++)for(let t=1;t<=50;t++){
 let a=[0],r=[];for(let j=0;j<n;j++){r.push(2+(t*13+j*17+t*j)%5);if(j)a.push(a.at(-1)+1+(t*17+j*31+t*j*7)%74);}
 let z=profile(a,r,p);count++;if(z.branch<z.best)activation++;
}
let ex=profile([0,125],[4,2],5);if(ex.best/ex.R!==.5||ex.branch!==0)throw Error("first activation");
let split=[];for(let r=3;r<=10;r++)for(let h=1;h<=3;h++){
 let a=r*(r-2)*h,b=r*(2*r-3)*h; // common scale chosen to meet cutoff
 let p=7;let E3=(3*(r-1)-r)*a,E2=(2*(r-1)-r)*b;
 if(E3!==E2)throw Error("balance");split.push([r,a,b,(r-1)*a/(r*b)]);
}
console.log({count,activation,ex,split:split.filter((x,i)=>i%3===0)});