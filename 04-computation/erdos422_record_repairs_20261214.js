"use strict";
const N=3000000,Q=new Int32Array(N+1),seen=new Uint8Array(2*N+2);
Q[1]=Q[2]=1;Q[3]=2;seen[1]=seen[2]=1;
let M=2,R=0,A0=0,A1=0,A2=0,U=0,F=0,J=0,B=0,S=2;
const milestones=new Set([10000,100000,1000000,N]);
for(let n=4;n<=N;n++){
 const a=n-Q[n-1],b=n-Q[n-2];if(Math.min(a,b)<=0||Math.max(a,b)>=n)throw Error("illegal "+n);
 const x=Q[n]=Q[a]+Q[b],old=Q[n-1],delta=x-M;
 if(old<M){if(delta===0)A0++;else if(delta===1)A1++;else if(delta>1)A2++;}
 if(delta>0){M=x;if(delta===1)U++;else{F++;J+=delta-1;}}
 if(!seen[x]){seen[x]=1;S++;if(delta<0)B++;}
 R+=Math.max(old-x,0);
 const E=M-S,A=2+U+F;
 if(E!==J-B||A+B!==S||U>5*(F+A0+A1+1)+A1||M>7+7*E+7*B+5*A0+6*A1)throw Error("budget "+n);
 if(milestones.has(n))console.log({n,M,E,A,B,A0,A1,A2,U,F,J,R});
}
if(M!==1538994||J!==1537566||B!==1296973||A0!==71||A1!==36||F!==1373||R!==24958613001)throw Error("census");

// Use one million as the label bound and lambda=22/25.
const tagged=new Uint8Array(1000001);tagged[1]=tagged[2]=1;
let mx=2,first=0,stop=0,early=2,late=0;
for(let n=4;n<=N;n++){
 const q=Q[n];mx=Math.max(mx,q);
 if(!first&&mx>1000000)first=n;
 if(!stop&&22*mx>25000000)stop=n;
 if(q<=1000000&&!tagged[q]){tagged[q]=1;if(stop)late++;else early++;}
}
if(first!==1805618||stop!==2099847||early!==863479||late!==39)throw Error("stopped repair census");
console.log({first,stop,unvisitedAtStop:1000000-early,late,unvisitedAtEnd:1000000-early-late});
