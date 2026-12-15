function arr(w,L){const p=Array(L+1).fill(0n);p[0]=1n;for(const v of w)for(let j=v;j<=L;j++)p[j]+=p[j-v];let s=0n,h=0n;return p.map(x=>{const res=h; s+=x; h+=s;return res;});}
function diff(a,h,j,n){return n?diff(a,h,j+h,n-1)-diff(a,h,j,n-1):a[j]}
function gcd(a,b){return b?gcd(b,a%b):a;}
let phases=0,exact=0;
for(const w of [[1],[1,2],[1,3],[1,2,4],[1,2,2],[1,3,9],[1,1,2,4],[1,4,16],[1,2,3]]){
 const P=w.reduce((a,b)=>a*b/gcd(a,b),1),d=w.length,W=BigInt(w.reduce((a,b)=>a+b,0)),U=BigInt(w.reduce((a,b)=>a+b*b,0)),prod=BigInt(w.reduce((a,b)=>a*b,1)),scale=24n*prod*Array.from({length:d+1},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
 const h=arr(w,(d+4)*P),R=h.map((a,m)=>{let l=BigInt(m);return scale*a-24n*l**BigInt(d+1)-12n*W*BigInt(d+1)*l**BigInt(d)-(3n*W*W-U-2n)*BigInt(d*(d+1))*l**BigInt(d-1)});
 for(let j=0;j<P;j++){if(diff(R,P,j,Math.max(0,d-1))!==0n)throw Error("top three coefficients");phases++;}
 for(let j=0;j<P;j++){if(diff(h,P,j,d+2)!==0n)throw Error("quasipoly");exact++;}
}
console.log({phases,exact});