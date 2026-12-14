
const pw=(a,k,n)=>{let z=1n;for(a=(a%n+n)%n;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const gcd=(a,b)=>b===0n?(a>=0n?a:-a):gcd(b,a%b);
const sm=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true;};


const cert=[["445768553","3",["2","2","2","139","400871"]],["1011212929","7",["2","2","2","2","2","2","2","3","3","11","199","401"]],["126598269053","2",["2","2","71","445768553"]],["253196538107","2",["2","126598269053"]],["1255867488837625351","3",["2","3","5","5","43","769","253196538107"]],["1397988546869563703","5",["2","97","571","132589","95182757"]],["8149009446603186302902489","19",["2","2","2","3","7","13","17","157","1397988546869563703"]],["35416350033570140791604157547153","15",["2","2","2","2","3","7","83","1011212929","1255867488837625351"]],["325972085708979575845924666063996081","11",["2","2","2","2","3","3","5","7","223","35591","8149009446603186302902489"]],["136097647040159281","61",["2","2","2","2","3","3","5","7","35099","769352443"]]], proved=new Set();
for(const [t,b,v] of cert){
 const n=BigInt(t),a=BigInt(b),fs=v.map(BigInt);
 if(fs.reduce((z,q)=>z*q,1n)!==n-1n||pw(a,n-1n,n)!==1n||fs.some(q=>!(proved.has(q.toString())||q<1000000000n&&sm(q))||gcd(pw(a,(n-1n)/q,n)-1n,n)!==1n))throw Error('certificate '+n);
 proved.add(t);
}
function verify(P,r,fac,expected){
 if(!proved.has(String(P)))throw Error('input not proven');
 const X=(P+r)/4n;if(fac.reduce((z,[q,e])=>z*q**BigInt(e),1n)!==X||fac.some(([q])=>!(proved.has(String(q))||q<1000000000n&&sm(q))))throw Error('factor box');
 const fs=[[P,1],...fac];let hit=[];
 function walk(k,a,b){
  if(k===fs.length){if((a+b)%r===0n&&a>b){const N=P*X,y=N*(a+b)/(r*b),z=N*(a+b)/(r*a);if(4n*X*y*z!==P*(X*y+X*z+y*z))throw Error('denoms');hit.push([String(y),String(z)]);}return;}
  const [q,e]=fs[k];
  for(let j=-e;j<=e;j++)walk(k+1,j>0?a*q**BigInt(j):a,j<0?b*q**BigInt(-j):b);
 }
 walk(0,1n,1n);if(hit.length!==expected)throw Error('count');
 return {P:String(P),r:String(r),X:String(X),hit};
}
const qs=[];let n=0;
for(let q=7941n;q<=2530111n;q+=9205n)if(sm(q)){n++;const P=3144n*q**5n-263n;if(pw(2n,P-1n,P)===1n)qs.push(Number(q));}
if(n!==30||qs.join()!=='541831,2530111')throw Error('fifth-power scan');
const B=9205,U0=31n**3n*38119n**2n,can=[];let cases=0;
function sp(n){return n>7&&n!==131&&n!==263&&sm(BigInt(n));}
for(let q=11;BigInt(q)**3n*121n<=U0;q+=2){
 if(!sp(q))continue;const q3=BigInt(q)**3n,u=Number(q3%35n),v=Number(q3%263n);
 for(let a=1;a<B;a++)if(u*(a*a%35)%35===26&&v*(a*a%263)%263===22)
  for(let s=a;q3*BigInt(s)**2n<=U0;s+=B)if(s!==q&&sp(s)){
   const U=q3*BigInt(s)**2n,P=3144n*U-263n;cases++;
   if(pw(2n,P-1n,P)===1n)can.push([q,s,String(P)]);
  }
}
if(cases!==8||JSON.stringify(can)!=='[[31,38119,"136097647040159281"],[31,21319,"42569767482565681"]]')throw Error('mixed scan');
for(const [U,num,den] of [[541831n**5n,608957017349n,1n],[31n**3n*21319n**2n,4045017814763n,3n]]){
 const P=3144n*U-263n,X=(P+131n)/4n,N=P*X,r=131n;
 if(num===den||num===P*den||den===P*num||(num+den)%r!==0n)throw Error('lower check');
 if(N*num%den!==0n||N*den%num!==0n||(N*N)%(N*num/den)!==0n)throw Error('contrary parent');
 const y=N*(num+den)/(r*den),z=N*(num+den)/(r*num);
 if(4n*X*y*z!==P*(X*y+X*z+y*z))throw Error('extra parent solution');
}
const A=3144n*2530111n**5n-263n,D=3144n*U0-263n;
console.log(JSON.stringify({n,cases,qs,can,rows:[verify(A,131n,[[3n,1],[13n,1],[59n,1],[35416350033570140791604157547153n,1]],1),verify(A,263n,[[2n,1],[3n,1],[131n,1],[2530111n,5]],3),verify(D,131n,[[3n,1],[273801433n,1],[41422247n,1]],1),verify(D,263n,[[2n,1],[3n,1],[131n,1],[31n,3],[38119n,2]],3)]}));