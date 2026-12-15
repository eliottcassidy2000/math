function add(...terms){const a=[];for(const [f,s,e] of terms)for(let i=0;i<f.length;i++)a[i+s]=(a[i+s]??0)+e*f[i];return Array.from({length:a.length},(_,i)=>a[i]??0);}
let Q=[1],H=[0],W=[0],V=[0],checks=0;
for(let k=1;k<=11;k++){
const N=2**k,p=Array.from({length:N},(_,i)=>i.toString(2).replaceAll("0","").length),D=Array(k).fill(0);
for(const [d,e] of [[1,1],[2,-1]]) for(let u=d;u<N;u++)for(let j=0;j+d<=u;j++)
 D[Math.max(p[j]+p[u-j]-p[u],p[j+d]+p[u-j-d]-p[u])]+=e;
const d=add([Q,0,1],[H,0,-2],[W,1,2],[V,1,-1]);
for(let j=0;j<Math.max(d.length,k);j++)if((d[j]??0)!==(D[j]??0))throw Error("histogram");
for(let s=2;s<=k+3;s++){const g=D.reduce((a,v,j)=>a+v*Math.max(0,s-1-j),0);if(g<=0)throw Error("bit budget");checks++;}
[Q,H,W,V]=[add([Q,0,3],[W,1,1]),add([Q,0,1],[H,0,1],[W,1,2]),add([Q,0,1],[W,1,3]),add([W,1,3],[V,1,1])];
}
console.log({depths:11,checks});