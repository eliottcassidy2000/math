// node collatz_signed_feedback_lookahead_20261211.js
'use strict';
const ix=x=>2*Math.floor(x/3)+(x%3)-1;
function machine(d,mode='feedback'){
 const M=3**d,P=3*M,N=2*M,K=N/3;
 const to=new Int32Array(N),take=new Int32Array(N).fill(-1);
 for(let j=0,u=1;j<N;j++){
   const sig=u%3===1?1:-1,z=(u-sig)/3;if(z%3&&(mode==='feedback'||sig===1))take[j]=ix(mode==='feedback'?z:M-z);
   u=(u+(u%2)*P)/2;to[j]=ix(u%M);
 }
 function step(a,b,q=1){
   let v=1e9,s=0;
   for(let j=0;j<N;j++){const w=take[j];if(w>=0&&a[w]<v){v=a[w];s=j;}}
   b.fill(-1e9);
   function run(lo,hi){for(let j=lo;j<hi;j++){
     const o=take[j];if(o>=0&&a[o]<v)v=a[o];v+=q;
     const r=to[j];if(v>b[r])b[r]=v;
   }}
   run(s,N);run(0,s);
 }
 return {M,P,N,K,step};
}
function controls(){
 let count=0;
 for(const mode of ['feedback','alternate'])for(let d=1;d<=4;d++){
   const {M,P,N,K,step}=machine(d,mode),a=new Int32Array(K),b=new Int32Array(K);
   for(let trial=0;trial<6;trial++){
     let q=trial%3+1;
     for(let i=0;i<K;i++)a[i]=((79*i+41*trial+23*i*i)%199)-100;
     step(a,b,q);
     for(let y=1;y<M;y++)if(y%3){
       let worst=-1e9;
       for(let h=0;h<3;h++){
         let x=y+h*M,best=1e9;
         for(let e=1;e<=N;e++){
           x=2*x%P;
           const sig=x%3===1?1:-1,z=(x-sig)/3;if(z%3&&(mode==='feedback'||sig===1))best=Math.min(best,q*e+a[ix(mode==='feedback'?z:M-z)]);
         }
         worst=Math.max(worst,best);
       }
       if(worst!==b[ix(y)])throw Error([d,trial,y,worst,b[ix(y)]]);
       count++;
     }
   }
 }
 return count;
}
function cycle(d,h,finish,shift,mode='feedback'){
 const {step,K}=machine(d,mode);
 let a=new Int32Array(K),b=new Int32Array(K),old,upper=-1e9,lower=1e9,fastest=1e9;
 const p=shift,q=finish-h;
 for(let i=0;i<=finish;i++){
   if(i===h)old=a.slice();
   if(i===finish)for(let j=0;j<K;j++)if(a[j]!==old[j]+shift)throw Error(['translation',d,i,j]);
   let high=0,low=1e9;
   for(let j=0;j<K;j++){if(a[j]>high)high=a[j];if(a[j]<low)low=a[j];}
   upper=Math.max(upper,q*high-p*i);
   lower=Math.min(lower,q*high-p*i);
   fastest=Math.min(fastest,q*low-p*i);
   if(i<finish){step(a,b);[a,b]=[b,a];}
 }
 return {d,h,finish,shift,states:K,worstIntercept:[lower,upper],allStartInterceptLower:fastest};
}

const checked=controls();
const tests=[[1,35,36,2],[2,35,36,2],[3,35,36,2],[4,35,36,2],[5,35,36,2],[6,35,41,11],[7,35,40,9],[8,35,54,33],[9,35,46,19],[10,35,45,17],[5,30,39,22,'alternate'],[8,50,57,16,'alternate'],[10,65,84,42,'alternate']];
console.log({checked,periods:tests.map(t=>cycle(...t))});
