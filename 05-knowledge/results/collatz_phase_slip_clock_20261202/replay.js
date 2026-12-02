const X=2**20, LIMIT=4096;
const A=[1n], Q=[0n], L=[0];
function grow(s){while(A.length<=s){let i=A.length;A.push(3n*A[i-1]);L.push(A[i].toString(2).length-1);Q.push(3n*Q[i-1]+(1n<<BigInt(L[i-1])));}}
const shadowBits=256, mod=1n<<BigInt(shadowBits), inv3=(2n*mod+1n)/3n;
grow(shadowBits);let shadow=0n, inv=1n;
for(let i=0;L[i]<shadowBits;i++){inv=inv*inv3%mod;shadow=(shadow-(inv<<BigInt(L[i])))%mod;}
shadow=(shadow+mod)%mod;
let uncertain=[], misses=[], max=null,maxNear=null,most=0,counts=new Map(), byHorizon=0;
for(let n=2;n<=X;n++){
  const N=BigInt(n);let x=N,h=0,s=0,M=1n,B=0n,slips=0,first=null,steps=[];
  do{
    if(x&1n){if(h!==L[s]){slips++;if(first===null)first=h;}x=(3n*x+1n)/2n;s++;grow(s);B=3n*B+M;steps.push([h+1,s,B]);}
    else x/=2n;
    M*=2n;h++;if(h>LIMIT)throw Error("cutoff");
  }while(M<=A[s]);
  if(M*x!==A[s]*N+B||h!==L[s]+1)throw Error("affine");most=Math.max(most,h);
  const t=first??(h-1); const low=1n<<BigInt(t+1);
  if(t>=shadowBits||((N-shadow)&(low-1n))!==(low>>1n))throw Error('shadow');
  const target=(M-A[s])*N;
  if(B>=target)misses.push(n);
  if(!max||B*max.t>max.B*target)max={n,h,s,slips,B,t:target};
  if(s>0)counts.set(slips,(counts.get(slips)||0)+1);
  if(Q[s]>=target){
    const prefix=steps.find(([_,p,b])=>Q[s]-(A[s]/A[p])*(Q[p]-b)<target);
    if(prefix&&prefix[0]<h)byHorizon++;
    uncertain.push({n,h,s,slips,B,Q:Q[s],t:target,read:prefix?.[0]??null,shadowAgreement:t,x});
    if(!maxNear||B*maxNear.Q>maxNear.B*Q[s])maxNear={n,B,Q:Q[s]};
  }
}
const str=(x)=>JSON.stringify(x,(_,y)=>typeof y==="bigint"?String(y):y);
console.log(str({X,most,misses,max,maxNear,byHorizon,zeroSlips:counts.get(0),uncertain}));
