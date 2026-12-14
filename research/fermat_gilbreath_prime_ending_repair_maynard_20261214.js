const pmax=16000000,N=1000000;
const sieve=new Uint8Array((pmax>>1)+1);
for(let p=3;p*p<=pmax;p+=2)if(!sieve[p>>1])for(let m=p*p;m<=pmax;m+=2*p)sieve[m>>1]=1;
const b=new Uint8Array(N);let j=0,last=0;
for(let p=3;p<=pmax&&j<N;p+=2)if(!sieve[p>>1]){b[j++]=(p>>1)&1;last=p;}
if(j!==N)throw Error("cap");
let freq=[[],[]];for(let i=0;i<N;){let u=i+1;while(u<N&&b[u]===b[i])u++;freq[b[i]].push(u-i);i=u;}
const out=[];
for(let P of [1,2,4,8,16,32,64,256,1024,4096,65536]){
 const one=new Int32Array(P), num=new Int32Array(P);let h=0;
 for(let i=0;i<N;i++){num[i%P]++;one[i%P]+=b[i];if(i>=P)h+=b[i]^b[i-P];}
 let R=0;for(let i=0;i<P;i++)R+=Math.min(one[i],num[i]-one[i]);
 const C=freq.map(a=>a.reduce((v,j)=>v+Math.max(j-P+1,0),0));
 if(R<Math.min(...C)||h>2*R)throw Error('bound');
 if(P===1||P===2||P===4||P===8||P===16||P===64||P===1024||P===65536)out.push({P,R,h,C});
}
console.log(JSON.stringify({N,last,maxRun:freq.map(a=>a.reduce((m,n)=>Math.max(m,n),0)),out}));