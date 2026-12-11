function permutations(xs) {
 if(!xs.length)return [[]];
 return xs.flatMap((x,i)=>permutations(xs.filter((_,j)=>i!==j)).map(p=>[x,...p]));
}
function compiler(m) {
 const ret=[];
 for(const pi of permutations(Array.from({length:m},(_,i)=>i))){
  const rad=Array.from({length:m+1},(_,i)=>i===0||i===m?2:3);
  const pow=[1];for(let i=0;i<=m;i++)pow.push(pow.at(-1)*rad[i]);
  const n=pow.at(-1),good=[],step=[];
  for(let s=0;s<n;s++){const d=rad.map((r,i)=>Math.floor(s/pow[i])%r);
    good[s]=d[0]===0 && pi.every((v,i)=>!i||d[i]===1||(d[i]===0&&pi[i-1]<v));}
  for(let a=0;a<(1<<m);a++){
    step[a]=Array.from({length:n},(_,s)=>{
     const d=rad.map((r,i)=>Math.floor(s/pow[i])%r),out=[];
     for(let i=0;i<=m;i++){
       if(i&&d[i]===0&&!(a>>pi[i-1]&1))continue;
       const end=i===m||!(a>>pi[i]&1);
       const after=i===0?(end?0:1):i===m?1:end?1:2;
       out.push(s+(after-d[i])*pow[i]);
     }
     return out;
    });
  }
  ret.push({n,good,step});
 }
 return ret;
}
function start(C){return C.map(({n})=>Array.from({length:n},(_,i)=>i===0?1:0));}
function move(C,d,a){return C.map(({n,step},k)=>{const out=Array(n).fill(0);for(let s=0;s<n;s++)if(d[k][s])for(const t of step[a][s])out[t]+=d[k][s];return out;});}
function count(C,d){return C.reduce((h,{good},i)=>h+d[i].reduce((z,t,s)=>z+(good[s]?t:0),0),0);}
function direct(w,m){
 const n=w.length+m;const out=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const f=j<w.length||i>=w.length||!((w[i]>>(j-w.length))&1);
  if(f)out[i]|=1<<j;else out[j]|=1<<i;
 }
 const dp=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<(1<<n);s++)for(let i=0;i<n;i++)if(dp[s*n+i]){
   let t=out[i]&~s;while(t){const b=t&-t,j=31-Math.clz32(b);dp[(s|b)*n+j]+=dp[s*n+i];t^=b;}
 }
 let h=0;for(let i=0;i<n;i++)h+=dp[((1<<n)-1)*n+i];return h;
}
let checked=0;const seeds={},counts=new Set(),ns=[];
function run(m,L,testL,need){
 const C=compiler(m);
 let checks=0;
 function walk(w,d){
  const h=count(C,d);
  if(w.length<=testL){if(h!==direct(w,m))throw Error(JSON.stringify({w,m,h,d:direct(w,m)}));checked++;}
  if(need){counts.add(h);if([49,63,343,10007,10009].includes(h)&&(!seeds[h]||w.length<seeds[h].length))seeds[h]=w;}
  if(w.length===L)return;
  for(let a=0;a<1<<m;a++)walk([...w,a],move(C,d,a));
 }
 walk([],start(C));
}
run(1,7,6,false);run(2,10,5,true);run(3,3,3,false);
let first=[];for(let i=1;i<=50001;i+=2)if(!counts.has(i))first.push(i);
console.log({checked,seeds,counts:counts.size,first:first.slice(0,15)});
