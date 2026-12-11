// Node or a JS console; no external dependencies.
const A=2n**90n,B=3n**43n;
const c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const D=d-(A+B)*c;
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inv(a,m){
 let b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("nonunit");
 return mod(s,m);
}
function params(M){
  const m=BigInt(M),J=inv(B,m)**2n;
  return [Number(mod(A*A*J,m)), Number(mod(D*J,m)), Number(mod((A+B)*c*J,m))];
}
function histogram(m,k,x){
 const [u,v,w]=params(m);
 let a=Array(m).fill(0n);a[x]=1n;
 for(let j=0;j<k;j++){
   const b=Array(m).fill(0n);
   for(let z=0;z<m;z++)if(a[z]){
     const s=((u*z-w)%m+m)%m;
     b[s]+=a[z];b[(s-v+m)%m]+=a[z];
   }
   a=b;
 }
 return a;
}
function order(u,p){let x=u,n=1;while(x!==1){x=x*u%p;n++;}return n;}

function chk(v,tag){if(!v)throw Error(tag);}
function chi(a,p){a=(a%p+p)%p;if(!a)return 0;for(let r=1;r<p;r++)if(r*r%p===a)return 1;return -1;}
function unitPair(p){
 const [u,v]=params(p),r=(p-1)/2,h=histogram(p,r,0),P=BigInt(p);
 const N=2n**BigInt(r);let n=2;while(chi(n,p)===1)n++;
 const E=(P*h[0]-N)/BigInt(r),J=h[Number(mod(BigInt(-v),P))]-h[Number(mod(BigInt(-v*n),P))];
 chk(E*E-P*J*J===4n,"norm one");return [E,J];
}
function powPair(a,b,p,n){let h=2n,k=0n;for(let i=0;i<n;i++){const x=h*a+p*k*b,y=h*b+k*a;chk(x%2n===0n&&y%2n===0n,"half units");h=x/2n;k=y/2n;}return [h,k];}
let tests=0;
for(const [p,k,t] of [[7,1,2],[7,2,1],[7,3,1],[11,2,1],[19,2,2],[29,1,3],[29,2,1],[53,1,2],[53,2,1],[113,1,1]]){
 const q=p**k,Q=BigInt(q),P=BigInt(p),r=(p-1)*p**(k-1)/2,N=2n**BigInt(t*r),start=2;
 const [u,v]=params(q);chk(v%p!==0&&order(u,q)===r,"literal order");
 const a=histogram(q,t*r,start);
 let exc=1n,units=[];
 if(p%8===3&&((t*r)&1))exc=-1n;
 if(p%8===5){const [A,B]=unitPair(p);for(let s=1;s<=k;s++)units.push(powPair(A,B,P,t*p**(k-s)));}
 for(let j=0;j<q;j++){
  const x=Number(mod(BigInt(-v*j+start),Q));
  let w=N;
  if(p%8!==5)w+=exc*(j===0?Q-1n:-1n);
  else for(let s=1;s<=k;s++){
    const y=p**(s-1),Y=BigInt(y),[A,B]=units[s-1];
    if(j%y)continue;
    if(j%(p*y)===0)w+=Y*(P-1n)*A/2n;
    else w+=Y*(-A+BigInt(chi(j/y,p))*P*B)/2n;
  }
  chk(w%Q===0n&&a[x]===w/Q,[p,k,t,j]);
 }
 tests++;
}
chk(tests===10,'test tally');console.log(tests+' prime-power tours passed');
