function booleanPascal(x){
 const a=Uint8Array.from(x);
 for(let bit=1;bit<a.length;bit*=2) for(let j=bit;j<a.length;j++) if(j&bit)a[j]^=a[j^bit];
 return a;
}
function diagonal(x){
 const n=x.length,p=booleanPascal(x.map(v=>v&1)),warm=new Uint32Array(n+1),out=new Uint8Array(n);
 for(let i=0;i<n;i++)warm[i+1]=warm[i]+(x[i]===1||x[i]===2);
 let j=-1,lo=0;
 while(lo<n){
   if(p[lo])j=lo;
   let end=lo+1;while(end<n&&!p[end])end++;
   const letters=new Uint8Array(end-lo);
   for(let i=0;i<letters.length;i++)letters[i]=j<0?x[i]>>1:+(warm[i+j+1]===warm[i]);
   const h=booleanPascal(letters);
   for(let i=0;i<h.length;i++)out[lo+i]=p[lo+i]+2*h[i];
   lo=end;
 }
 return out;
}
function wall(row){
 if(row[0]!==1||row.slice(1).some(v=>v<0||v>6||v%2))throw Error("not a supplied anchored cap-six row");
 const d=diagonal(row.slice(1).map(v=>v/2));
 for(let t=0;t<d.length;t++)if(d[t]>=2)return {index:t+1,height:2*d[t]-1};
 return null;
}
function brute(x){let y=[];while(x.length){y.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}return y;}
let checked=0;
for(let n=0;n<=8;n++)for(let b=0;b<4**n;b++){
 let x=Array.from({length:n},(_,i)=>(b>>(2*i))&3);
 if(String(brute(x))!==String(diagonal(x)))throw Error(x);
 const full=brute([1,...x.map(z=>2*z)]);
 const first=full.findIndex(z=>z!==1),a=wall([1,...x.map(z=>2*z)]);
 if(first<0?a!==null:!a||a.index!==first||a.height!==full[first])throw Error(full);checked++;
}
function primes(N){const p=[],t=new Uint8Array(105000);for(let i=2;i<t.length&&p.length<N;i++)if(!t[i]){p.push(i);for(let j=i*i;j<t.length;j+=i)t[j]=1;}return p;}
function fixture(n){let row=primes(n),k=0;while(row[0]!==1||row.slice(1).some(v=>v>6||v%2)){row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));k++;if(row.length&&row[0]!==1)throw Error('failure before supplied cap');if(!row.length)throw Error("no capped row");}return {n,firstCapSix:k,firstBadLater:wall(row),firstEntries:row.slice(0,12)};}
console.log({checked,fixtures:[100,1000,10000].map(fixture)});
