const F=[0,1];for(let j=2;j<=12;j++)F[j]=F[j-1]+F[j-2];let checked=0;
for(let n=1;n<=10;n++){
 const N=3**n,P=Array.from({length:n},(_,i)=>3**i),A=new Int32Array(N);
 for(let b=0;b<N;b++){
   let z=0,x=b;
   const S=x%3===2;let t=x%3;
   for(let i=0;i<n;i++){x=Math.floor(x/3);const q=i===n-1?S:x%3===2;
      const r=(t!==0)^q;z+=(r?2:+(t===2))*P[i];t=x%3;
   }
   A[b]=z;
 }
 for(let depth=1;depth<=8;depth++){
  const K=new Int32Array(N);
  for(let x=0;x<N;x++){let y=x;for(let t=0;t<depth;t++)y=A[y];K[y]++;}
  let M=0,ct=0,ws=[];for(let x=0;x<N;x++)if(K[x]>=M){if(K[x]>M){M=K[x];ct=0;ws=[];}ct++;if(ws.length<8)ws.push(x.toString(3).padStart(n,'0'));}
  if(M<F[n-1]+F[n+1]||M>(2**(depth-1))*F[n+2])throw Error([n,depth,M]);
  const b=parseInt((depth%2?'2':'1').repeat(n),3);
  if(K[b]<F[n-1]+F[n+1])throw Error('homogeneous lower bound');
  checked+=N;
 }
}
console.log(checked);
