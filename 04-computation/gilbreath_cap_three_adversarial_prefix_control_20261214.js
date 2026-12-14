
function next(w,q){return w.map((v,i)=>Math.abs(v-(w[i+1]??q)));}
function drive(w,C){
 const n=w.length;
 if(n===1&&w[0]>=2)return [0];
 const p=w.map(x=>x&1);
 for(let t=0;t<n;t++)for(let i=0;i<n-1;i++)p[i]^=p[i+1];
 const v=Array(n).fill(0);
 for(let j=0;j<n;j++)if(p[j]){
   v[j]=1;for(let i=j;i<n;i++)if(((n-1-i)&(n-1-j))===n-1-i)p[i]^=1;
 }
 let a=w.slice();
 for(let j=0;j<n;j++){a=next(a,v[j]*C);if(a[0]>=2)return v.slice(0,j+1);}
 if(a.some(x=>x&1))throw Error("not even");
 if(a.every(x=>x===0))v[n-1]=1;
 for(let i=0;i<n-1;i++)v.push(0);
 a=w.slice();for(let j=0;j<v.length;j++){a=next(a,v[j]*C);if(a[0]>=2)return v.slice(0,j+1);}
 throw Error(JSON.stringify({w,C,v}));
}
function invert(d,C,a=0){
 const b=[];
 for(let t=0;t<d.length;t++){
  let x=d[t];for(let j=(t-1)&t;t&&j!==t;j=(j-1)&t){x^=b[j];if(j===0)break;}
  b.push(x);
 }
 return b.map(x=>a+C*x);
}
function failure(w,tail){
 let a=w.concat(tail);for(let t=0;t<tail.length;t++)a=a.slice(1).map((x,j)=>Math.abs(a[j]-x));
 return a[0]>=2;
}
let tests=0;
for(let n=1;n<=7;n++)for(let v=0;v<4**n;v++){
 const w=Array.from({length:n},(_,i)=>(v>>>(2*i))&3);
 const d=drive(w,3),a=invert(d,3);
 if(d.length>2*n-1||!failure(w,a))throw Error(JSON.stringify({w,d,a}));
 const first=14,p=next(w,first),dd=drive(p,15),aa=invert([0,...dd],15,14);
 if(aa.length>2*n||!failure(w,aa))throw Error(JSON.stringify({w,dd,aa}));
 tests++;
}
if(tests!==21844)throw Error("coverage");
function complete(w){let S=0;for(let i=w.length-1;i>=0;i--){if(w[i]>S+1)return false;S+=w[i];}return true;}
function neww(w,x){const z=[x];for(const v of w)z.push(Math.abs(z.at(-1)-v));return z;}
for(let A=2;A<=40;A++){
 const bad=[A,...Array(2*A-3).fill(1)],good=[A,...Array(2*A-2).fill(1)];
 if(complete(neww(bad,A+1)))throw Error("sharpness");
 for(let x=0;x<=3*A;x++)if(complete(neww(good,x))!==(x<=3*A-1))throw Error("ceiling");
}
