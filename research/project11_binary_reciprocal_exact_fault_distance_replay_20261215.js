const mask=(n)=> (1n<<BigInt(n+1))-1n;
function cv(P,n){let z=1n;for(let i=1;i<=n;i++){let y=0n;for(let j=1;j<=i;j++)y^=(P>>BigInt(j))&(z>>BigInt(i-j))&1n;z|=y<<BigInt(i);}return z;}
function rev(P,n){let q=0n;for(let i=0;i<=n;i++)q|=((P>>BigInt(i))&1n)<<BigInt(n-i);return q;}
function pop(x){let z=0;while(x){x&=x-1n;z++;}return z;}
const bit=i=>1n<<BigInt(i);
function dist(P,Q,n){return pop(cv(P,n)^cv(Q,n))+pop(cv(rev(P,n),n)^cv(rev(Q,n),n));}
function test(){
 let cases=0,pairs=0, witness=0;const hist={};
 for(let n of [2,3,6,11]){
   let min=Infinity;
   for(let P=bit(n)+1n;P<=mask(n);P+=2n){
    const a=cv(P,n);
    for(let i=1;i<=n;i++){
     const Q=cv(a^bit(i),n);
     if((Q&bit(n))&&dist(P,Q,n)===2)throw Error(["distance2",n,P,Q]);
     cases++;
    }
    if(n<=3)for(let Q=bit(n)+1n;Q<P;Q+=2n){min=Math.min(min,dist(P,Q,n));pairs++;}
   }
   hist[n]=n<=3?min:dist(n===6?71n:2065n,n===6?67n:2049n,n);
 }
 const lift=(x,g)=>{let y=0n;for(let i=0;x;i++,x>>=1n)if(x&1n)y|=bit(g*i);return y;};
 for(let n=4;n<=200;n++){
  if(n===6||n===11)continue;
  let P,Q, f=[[4,27n,21n],[5,57n,39n],[7,251n,223n]].find(([d])=>n%d===0);
  if(f){P=lift(f[1],n/f[0]);Q=lift(f[2],n/f[0]);}else {
    let k=Math.floor((n-1)/4);if(!(4*k<n&&n<5*k))throw Error(["cover",n]);
    Q=1n|bit(k)|bit(n);P=Q|bit(2*k);
  }
  if(dist(P,Q,n)!==2)throw Error(["construction",n,P,Q]);witness++;
 }
 if(JSON.stringify(hist)!==JSON.stringify({2:4,3:4,6:3,11:3}))throw Error("hist");
 return {cases,pairs,witness,hist};
}
console.log(test());
