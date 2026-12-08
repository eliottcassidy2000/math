
function H(a){let n=a.length,F=(1<<n)-1,D=new Int32Array((F+1)*n),ans=0;for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){let k=31-Math.clz32(x&-x),v=D[s*n+k];if(v)for(let y=a[k]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}for(let j=0;j<n;j++)ans+=D[F*n+j];return ans;}
function frame(n,k){let a=Array(n).fill(0);for(let i=0;i+1<n;i++)a[i]|=1<<(i+1);let l=0;
for(let i=0;i<n;i++)for(let j=i+2;j<n;j++,l++)if(k>>l&1)a[j]|=1<<i;else a[i]|=1<<j;return a;}
function strong(a){for(let u=0;u<a.length;u++){let s=1<<u,t;do{t=s;for(let v=0;v<a.length;v++)if(t>>v&1)s|=a[v]}while(s!==t);if(s!==(1<<a.length)-1)return false;}return true;}

const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function words(a){
 const R=[];
 function go(w,S){if(w.length===a.length){R.push(w);return;}
  for(let i=0;i<a.length;i++)if(!(S>>i&1)&&(!w.length||(a[w.at(-1)]>>i&1)))go([...w,i],S|(1<<i));}
 go([],0);return R;
}
function successor(a){
 const n=a.length,M=(1<<n)-1, cache=new Map();
 function rest(S,v){
   if(S===M)return 1;
   const key=S*n+v;
   if(!cache.has(key)){let t=0;for(let i=0;i<n;i++)if(!(S>>i&1)&&(a[v]>>i&1))t+=rest(S|(1<<i),i);cache.set(key,t);}
   return cache.get(key);
 }
 function unrank(r){
   const P=[];let s=0;
   while(s!==M){let hit=false;for(let i=0;i<n;i++)if(!(s>>i&1)&&(!P.length||(a[P.at(-1)]>>i&1))){
     let m=rest(s|1<<i,i);if(r>=m){r-=m;continue;}P.push(i);s|=1<<i;hit=true;break;
   }if(!hit)throw Error("out of range");}
   return P;
 }
 const count=Array.from({length:n},(_,i)=>rest(1<<i,i)).reduce((x,y)=>x+y,0);
 return {count,unrank};
}
const rows=[
 [[10,28,24,16,1],7],
 [[14,28,56,48,33,1],21],
 [[30,60,56,49,32,1],21],
 [[14,12,9,1],7]
];
for(const [a,k] of rows){eq(H(a),k);const o=successor(a);eq(o.count,k);eq(Array.from({length:k},(_,j)=>o.unrank(j)),words(a));}
const spectra=[],max=[],relax=[];
for(let n=2;n<=6;n++){
 const V=new Set();let W=0;const D=new Set();
 for(let k=0;k<(1<<((n-1)*(n-2)/2));k++){
   const a=frame(n,k),h=H(a);W=Math.max(h,W);if(strong(a))V.add(h);
   if(n<=5)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    const b=a.slice();b[i]|=1<<j;b[j]|=1<<i;D.add(H(b));
   }
 }
 spectra.push([...V].sort((x,y)=>x-y));max.push(W);relax.push([...D].sort((x,y)=>x-y));
}
eq(spectra,[[],[3],[5],[9,11,13,15],[15,17,19,23,25,27,29,31,33,37,41,43,45]]);
eq(max.slice(0,4),[1,3,5,15]);
for(const S of relax.slice(0,4))if(S.includes(7)||S.includes(21))throw Error("unexpected relaxed count");
console.log("PASS: path-word cycles, finite strong spectra, and all sharp relaxed examples");
