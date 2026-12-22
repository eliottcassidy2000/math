let binMemo=new Map,lagMemo=new Map;
function qb(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let key=n+","+k;if(binMemo.has(key))return binMemo.get(key);let a=1n,b=1n;for(let i=0;i<k;i++){a*=((1n<<BigInt(n-i))-1n);b*=((1n<<BigInt(i+1))-1n);}if(a%b)throw Error("qbinom");let z=a/b;binMemo.set(key,z);return z}
function lag(d){if(lagMemo.has(d))return lagMemo.get(d);let a=1n;for(let i=1;i<=d;i++)a*=((1n<<BigInt(i))+1n);lagMemo.set(d,a);return a;}
const memo=new Map;
function count(g,N,f){
 if(N<=1)return 1n;
 let key=g+","+N+":"+f.slice(1,N+1).join(",");if(memo.has(key))return memo.get(key);
 let r=f[N],d=g-r,hi=Math.floor(N/2)+1,ell=new Int32Array(N+2);ell[1]=g;ell[N]=r;let ans=0n;
 function build(j,hprev,kprev,ways){
  if(j<hi){let hp=hprev-kprev,dp=d-kprev;
   let L=ways*(1n<<BigInt(hp*(2*dp-hp+1)/2))*lag(dp-hp);
   for(let i=2;i<hi;i++)ell[i]=g-f[N+1-i]+ell[N+1-i];
   let ff=new Int32Array(N+1);
   for(let i=1;i<N;i++){ff[i]=f[i]-ell[i]+ell[i+1];if(ff[i]<0||i>1&&ff[i]>ff[i-1])throw Error("quotient")}
   if(ff[N-1]+ff[1]!==2*g)throw Error("duality "+[g,N,...ff]);
   ans+=L*count(g,N-1,ff);return;
  }
  let h=f[j]-r,a=h-hprev;for(let b=0;b<=a;b++){let k=kprev+b;if(k>d)continue;ell[j]=r+k;build(j-1,h,k,ways*qb(a,b)*(1n<<BigInt(b*(hprev-kprev))));}
 }
 build(N-1,0,0,1n);memo.set(key,ans);return ans;
}
function C(n,k){if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a}
let out=[];for(let m=4;m<=7;m++){let g=1+(m-3)*2**(m-2),N=m-3,f=new Int32Array(N+2);for(let j=N;j>=1;j--){let e=j+1,b=e*C(m,e+1)-C(m-1,e-1);f[j]=b+f[j+1];}let ans=count(g,N,f);out.push({m,g,N,b:f.slice(1,N+1),digits:String(ans).length,head:String(ans).slice(0,30),tail:String(ans).slice(-30),ans:m<=5?String(ans):undefined});}
console.log({out,memo:memo.size});
function pop(x){let n=0;while(x){n++;x&=x-1}return n}
function pairing(x,y,g){let mask=(1<<g)-1;return pop(((x&mask)&(y>>g))^((y&mask)&(x>>g)))%2}
function allLag(g){let curr=new Map([["0",[0]]]);for(let k=0;k<g;k++){let next=new Map;for(let L of curr.values())for(let x=1;x<1<<(2*g);x++)if(!L.includes(x)&&L.every(y=>pairing(x,y,g)===0)){let S=L.concat(L.map(y=>x^y)).sort((a,b)=>a-b);next.set(S.join(","),S)}curr=next;}return [...curr.values()]}
let LM=[null,allLag(1),allLag(2),allLag(3)],BM=new Map;
function bcount(g,N,f){
 if(N<=1)return 1n;let key=g+","+N+":"+f.slice(1,N+1).join(",");if(BM.has(key))return BM.get(key);
 let mult=Array(N+1).fill(0);mult[0]=2*g-f[1];for(let j=1;j<=N;j++)mult[j]=f[j]-(f[j+1]||0);
 let E=[];for(let a=0;a<=N/2;a++){let n=a===N-a?mult[a]/2:mult[a];for(let j=0;j<n;j++)E.push(a);}
 if(E.length!==g)throw Error("pairs");
 E=E.concat(E.map(a=>N-a));let masks=[];for(let j=1;j<=N;j++)masks[j]=E.reduce((m,e,i)=>m|(e>=j?1<<i:0),0);
 let ans=0n;for(let L of LM[g])if(L.every(x=>(x&~masks[1])===0)){
  let ell=Array(N+2).fill(0);for(let j=1;j<=N;j++)ell[j]=Math.log2(L.filter(x=>(x&~masks[j])===0).length);
  let ff=new Int32Array(N+1);for(let j=1;j<N;j++)ff[j]=f[j]-ell[j]+ell[j+1];ans+=bcount(g,N-1,ff);
 }
 BM.set(key,ans);return ans;
}
let checks=0;for(let g=1;g<=3;g++)for(let N=2;N<=5;N++){
 function rec(a){if(a.length<g){for(let x=a.at(-1)||0;x<=N/2;x++)rec(a.concat(x));return}
 let E=a.concat(a.map(x=>N-x)),f=new Int32Array(N+2);for(let j=1;j<=N;j++)f[j]=E.filter(x=>x>=j).length;
 let u=count(g,N,f),v=bcount(g,N,f);if(u!==v)throw Error([g,N,a,String(u),String(v)]);checks++;
 }rec([]);
}
console.log({checks,lag:LM.slice(1).map(a=>a.length),memo:BM.size});