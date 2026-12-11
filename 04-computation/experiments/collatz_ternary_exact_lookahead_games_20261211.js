// node collatz_ternary_exact_lookahead_games_20261211.js
'use strict';
const ix=x=>2*Math.floor(x/3)+(x%3)-1;
function machine(d){
 const M=3**d,P=3*M,N=2*M,K=N/3;
 const to=new Int32Array(N),take=new Int32Array(N).fill(-1);
 for(let j=0,u=1;j<N;j++){
   if(u%3===1&&((u-1)/3)%3)take[j]=ix((u-1)/3);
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
 for(let d=1;d<=4;d++){
   const {M,P,N,K,step}=machine(d),a=new Int32Array(K),b=new Int32Array(K);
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
           if(x%3===1&&((x-1)/3)%3)best=Math.min(best,q*e+a[ix((x-1)/3)]);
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
function cycle(d,h,finish,shift){
 const {step,K}=machine(d);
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
 if(d===13&&(upper!==34||lower!==0))throw Error(['intercept',d,lower,upper]);
 return {d,h,finish,shift,states:K,worstIntercept:[lower,upper],allStartInterceptLower:fastest};
}
function bracket12(){
 const {step,K}=machine(12);
 let a=new Int32Array(K),b=new Int32Array(K);
 const x=new Int32Array(K).fill(1e9),y=new Int32Array(K).fill(-1e9);
 for(let i=0;i<=189;i++){
   if(i>=141)for(let j=0;j<K;j++){
      x[j]=Math.min(x[j],34*a[j]-73*(i-141));
      y[j]=Math.max(y[j],7*a[j]-15*(i-141));
   }
   if(i<189){step(a,b);[a,b]=[b,a];}
 }
 step(x,b,34);for(let j=0;j<K;j++)if(b[j]>73+x[j])throw Error(['d12 upper',j]);
 step(y,b,7);for(let j=0;j<K;j++)if(b[j]<15+y[j])throw Error(['d12 lower',j]);
 return {d:12,lower:[15,7],upper:[73,34],states:K};
}
const count=controls();
const cycles=[[1,20,21,4],[2,20,21,3],[3,20,23,8],[4,20,22,5],[5,20,22,5],
              [6,20,25,12],[7,20,39,44],[8,22,26,9],[9,70,79,20],[10,80,85,11],
              [11,71,83,26],[13,110,118,17]];
console.log({directControls:count});
for(const c of cycles)console.log(cycle(...c));
console.log(bracket12());
