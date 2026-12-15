const assert=require('node:assert/strict');
function intervals(n,d){
 const lim=Math.ceil(n*(Math.log(n)+Math.log(Math.log(n))));
 const s=new Uint8Array((lim>>1)+1);
 for(let p=3;p*p<=lim;p+=2)if(!s[p>>1])for(let k=p*p;k<=lim;k+=2*p)s[k>>1]=1;
 const a=new Uint8Array(n-2); let seen=1,prev=0;
 for(let p=3;p<=lim&&seen<n;p+=2)if(!s[p>>1]){
  const b=(p>>1)&1;if(seen>=2)a[seen-2]=b^prev;prev=b;seen++;
 }
 assert.equal(seen,n);
 let L=a.length;for(let bit=1;bit<=d-1;bit*=2)if((d-1)&bit){for(let i=0;i<L-bit;i++)a[i]^=a[i+bit];L-=bit;}
 for(let k=1;k<L;k*=2)for(let off=k;off<L;off+=2*k)for(let j=off;j<Math.min(off+k,L);j++)a[j]^=a[j-k];
 let init=a.indexOf(1); if(init<0||init>=L)init=L;
 const I=[];if(init>0)I.push([0,init]); // forced prefix complement bits aggregated in one sum, not this interval clause
 let rec=0, left=-1;
 for(let k=init;k<L;){
  let j=k;k++;while(k<L&&!a[k])k++;
  const l=k-j;
  if(l>rec){for(let i=rec;i<l;i++){const lo=Math.max(i,init);if(lo===left)continue;left=lo;I.push([lo,i+j+1]);}rec=l;}
 }
 const clauses=(init?I.slice(1):I);
 const H=Array.from({length:init},(_,i)=>[i,i+1]).concat(clauses);
 const cuts=new Set();
 for(const [l,r] of H){if(r-l>1){cuts.add(l);cuts.add(r);}else{
   if(!H.some(([a,b])=>a===l-1&&b===l))cuts.add(l);
   if(!H.some(([a,b])=>a===r&&b===r+1))cuts.add(r);
 }}
 const nontriv=H.filter(([l,r])=>r>l+1).length;
 const singletonRuns=H.filter(([l,r])=>r===l+1&&!H.some(([a,b])=>a===l-1&&b===l)).length;
 return {n,d,init,intervals:I,cutCount:cuts.size,bound:Math.ceil(cuts.size/2),upper:nontriv+singletonRuns,earlier:I.length};
}
for (const [n,d,lo,hi] of [[10000,56,11,14],[100000,92,15,17],[1000000,141,20,22],[2000000,161,20,20],[8000000,171,23,24]]) {
 const out=intervals(n,d);assert.equal(out.bound,lo);assert.equal(out.upper,hi);console.log(out);
}
let seed=6981;const rng=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>22);
for(let rep=0;rep<1000;rep++){
 const n=3+rep%5,I=[];for(let l=0;l<n;l++)for(let r=l+1;r<=n;r++)if(rng()%6===0)I.push([l,r]);
 const H=I.filter(([l,r])=>!I.some(([a,b])=>l<=a&&b<=r&&(a!==l||b!==r)));
 const m=H.map(([l,r])=>((1<<r)-(1<<l)));
 const pass=x=>m.every(y=>(x&y)!==0);
 for(let cut=1;cut<n;cut++){
  const change=Array.from({length:1<<n},(_,x)=>x).some(x=>{
   const b=((x>>(cut-1))^(x>>cut))&1;
   return pass(x)!==pass(x^(b?3<<(cut-1):0));
  });
  const singleton=l=>H.some(([a,b])=>a===l&&b===l+1);
  const always=H.some(([l,r])=>r>l+1&&(l===cut||r===cut));
  assert.equal(change,always||singleton(cut-1)!==singleton(cut));
 }
}
console.log('1000 small antichain checks passed');
