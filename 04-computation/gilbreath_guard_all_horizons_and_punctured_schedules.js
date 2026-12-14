
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const high=j=>2**Math.floor(Math.log2(j));
function radius(j,l){
 const M=high(j), a=j-M;
 let rad=M, early=0;
 for(let b=0;2**b<=a;b++)if(a&(1<<b)){
  const p=2**b,g=p-a%p;
  rad+=2**pc(a>>(b+1))*Math.max(0,g-l);early=Math.max(early,g);
 }
 return [rad,j+early];
}
function col(j,t){let z=0;for(let k=0;k<j;k++)if(!(t&k))z|=1<<k;return z;}
function add(d,v){for(let s=0;s<d.length;s++){const t=s^v;if(s<t){const a=d[s],b=d[t];d[s]=Math.min(a,b+1);d[t]=Math.min(b,a+1);}}}
const max=d=>d.reduce((a,x)=>x<99?Math.max(a,x):a,0);
let dense=0,sparse=0;
for(let j=1;j<=16;j++){
 const M=high(j),n=1<<j,d=new Uint8Array(n).fill(99);d[0]=0;
 for(let N=1;N<=2*M+3;N++){
  add(d,col(j,N-1));
  if(N>=j){const r=radius(j,N-j)[0];if(max(d)!==r)throw Error(JSON.stringify({j,N,r,m:max(d)}));dense++;}
 }
}
function exactSparse(j,L){
 const M=high(j), a=j-M,n=1<<j, d=new Uint8Array(n).fill(99);d[0]=0;
 for(const t of L)add(d,col(j,t));
 const S=new Set(L.map(t=>t%(2*M))),D=[...S].filter(t=>t<M&&S.has(t+M));
 let non=0;for(let mask=0;mask<2**D.length;mask++){let v=0;for(let z=0;z<D.length;z++)if(mask&(1<<z))v^=col(a,D[z]);if(!v)non|=mask;}
 const predicted=S.size-pc(non);
 if(max(d)!==predicted)throw Error(JSON.stringify({j,L,predicted,seen:max(d)}));sparse++;
}
for(const j of [1,2,3,4,5,6,7]){const n=2*high(j);for(let h=0;h<2**n;h++)exactSparse(j,Array.from({length:n},(_,i)=>i).filter(i=>h&(1<<i)));}
let rng=1;
for(let j=8;j<=12;j++)for(let c=0;c<60;c++){const n=4*high(j);exactSparse(j,Array.from({length:n},(_,i)=>i).filter(i=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng>>>31;}));}
console.log(JSON.stringify({dense,sparse,j53:Array.from({length:13},(_,l)=>radius(53,l)[0]),j15:Array.from({length:5},(_,l)=>radius(15,l)[0])}));