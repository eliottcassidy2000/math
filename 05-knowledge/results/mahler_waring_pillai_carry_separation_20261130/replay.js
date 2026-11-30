const assert=require('node:assert/strict');
let total=0, repeats=0;
for(let [a,b] of [[3n,2n],[4n,3n],[5n,2n],[7n,6n],[2187n,1024n]])for(let u=1n;u<=25n;u++){
 const v=17n, nums=[], fr=[], A=[], B=[], S=[];
 let ap=1n,bp=1n;
 for(let j=0;j<=32;j++){let N=u*ap,D=v*bp;nums.push(N/D);fr.push([N%D,D]);A.push(ap);B.push(bp);ap*=a;bp*=b;}
 for(let j=0;j<32;j++)S.push(b*nums[j+1]-a*nums[j]);
 for(let i=0;i<32;i++)for(let j=i+1;j<32;j++){
  let L=0;while(j+L<32&&S[i+L]===S[j+L])L++;
  let d=nums[j]-nums[i],Q=A[j]-A[i]*B[j-i];
  const [ti,di]=fr[i], [tj,dj]=fr[j], [til,dil]=fr[i+L], [tjl,djl]=fr[j+L];
  assert.equal(u*Q-v*B[j]*d,(tj*di-ti*dj)*v*B[j]/(di*dj));
  assert.equal((tj*di-ti*dj)*dil*djl*a**BigInt(L),(tjl*dil-til*djl)*di*dj*b**BigInt(L));
  assert.equal(d%(b**BigInt(L)),0n);total++;if(L)repeats++;
 }
}
let low=new Set(['101','10100000']);
for(let j=3;j<=7;j++)assert(18n*2n**BigInt(j)>3n**BigInt(j));
assert(18n*2n**8n<3n**8n);
let p2=1n,p3=1n,min=null, record=[];
for(let k=1;k<=5000;k++){
 p2*=2n;p3*=3n;let m=p3/p2,r=p3%p2;assert(m+r<=p2);
 const gap=p2-r;
 if(min===null||gap*min[1]<min[0]*p2){min=[gap,p2];record.push(k);}
}
console.log('exact rational two-start checks '+total+'; positive-length repeats '+repeats);
console.log('Waring criterion checked for k=1,...,5000; new upper-gap minima at '+record.join(', '));
console.log('old macro carry recentering',4726-4*1163,4727-4*1163);
