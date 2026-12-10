# A boundary census of 31 third starters for Carmichael support minima

December 10, 2026. The [fixed {3,7,43} census](riemann_carmichael_3743_exposure_census_20261210.md) found grade-three minimizers but never a unique one in its box. This audit changes the third starter, keeping the odd part near the minimum row demand of the proposed triple.

Take every prime Q=2·3^i·7^j+1 other than 7 and 43, with 1≤i≤28 and 0≤j≤5. There are 31. For each Q use

    D=3^a 7^b Q^c,
    i+1≤a≤i+3,   max(1,j)≤b≤j+2,   1≤c≤5.

The proposed support {3,7,Q} is feasible at grade three in all these rails: its demands are 3^(i+1)·7^j and its three own rows absorb the leftovers. But it is **not even minimizing on any of the 1,290 rails**. The global minimum grade is one on 68 rails and two on 1,222 rails. The calculation includes every possible low-grade prime, not merely the named starters or a prefix.

All centers Q are certified using the factorization of Q−1. For each Q every candidate p has p−1=2^w3^a'7^b'Q^c' with w≤3 and exponents bounded by the box. A support supplies a lower corner of demand: coordinates can increase beyond that corner only when their own prime is selected. Thus one pass through the low-grade support sums counts every rail. Strong probable-prime tests reject only by actual compositeness witnesses; every acceptance uses the complete factorization of p−1 and the prime-factor order tests. The test is finite and is not an obstruction to three-prime minima outside these boundary boxes.

## Exact replay

```js
const result=(()=>{
function pow(a,e,n){
 let x=1n;
 while(e){if(e&1n)x=x*a%n; a=a*a%n; e>>=1n;}
 return x;
}
function composite(n){
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])
  if(n%p===0n)return n!==p;
 let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  a%=n;if(!a)continue;
  let x=pow(a,d,n);if(x===1n||x===n-1n)continue;
  for(let i=1;i<s&&x!==n-1n;i++)x=x*x%n;
  if(x!==n-1n)return true;
 }
 return false; // not certified composite; no primality claim
}
function gcd(a,b){a=a<0n?-a:a;while(b){const r=a%b;a=b;b=r;}return a;}
function cert(n,F){
 if(composite(n))return false;
 for(const p of F)if(![2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n].some(a=>pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/p,n)-1n,n)===1n))
  throw Error("prime not certified "+n);
 return true;
}


function scan(Q,I,J){
 const A=I+3,B=J+2,C=5, p0=3n,p1=7n;
 const arr=[];
 for(let w=1;w<=3;w++)for(let a=0;a<=A;a++)for(let b=0;b<=B;b++)for(let c=0;c<=C;c++){
  const p=(1n<<BigInt(w))*p0**BigInt(a)*p1**BigInt(b)*Q**BigInt(c)+1n;
  if(cert(p,[2n,...(a?[3n]:[]),...(b?[7n]:[]),...(c?[Q]:[])]))arr.push([w,a,b,c,p===3n?1:p===7n?2:p===Q?4:0]);
 }
 const hist=Array.from({length:(A+1)*(B+1)*(C+1)},()=>[0,0,0,0]);
 const key=(a,b,c)=>(a*(B+1)+b)*(C+1)+c;
 function add(w,a,b,c,m){
  if(a>A||b>B||c>C)return;
  for(let i=Math.max(I+1,a);i<=((m&1)?A:a);i++)for(let j=Math.max(1,J,b);j<=((m&2)?B:b);j++)for(let k=Math.max(1,c);k<=((m&4)?C:c);k++)hist[key(i,j,k)][w]++;
 }
 for(let i=0;i<arr.length;i++){
  const [w,a,b,c,s]=arr[i];add(w,a,b,c,s);
  for(let j=i+1;j<arr.length&&w+arr[j][0]<=3;j++){
    const [v,d,e,f,t]=arr[j], A1=a+d,B1=b+e,C1=c+f,W=w+v,S=s|t;
    if(A1>A||B1>B||C1>C)continue;
    add(W,A1,B1,C1,S);
    for(let k=j+1;k<arr.length&&W+arr[k][0]<=3;k++){
      const [u,g,h,l,r]=arr[k];add(W+u,A1+g,B1+h,C1+l,S|r);
    }
  }
 }
 let ans=[], H=[0,0,0,0],m=Infinity;
 for(let a=I+1;a<=A;a++)for(let b=Math.max(1,J);b<=B;b++)for(let c=1;c<=C;c++){
  const n=hist[key(a,b,c)];
  const w=[1,2,3].find(i=>n[i]);H[w]++;if(w===3){if(n[3]<m){ans=[];m=n[3];}if(n[3]===m)ans.push({a,b,c,min:n[3]});}
 }
 return {H,min:m,ans};
}
let out=[];
for(let i=1;i<=28;i++)for(let j=0;j<=5;j++){
 const q=2n*3n**BigInt(i)*7n**BigInt(j)+1n;
 if(q===7n||q===43n||!cert(q,[2n,3n,...(j?[7n]:[])]))continue;
 out.push([String(q),i,j,scan(q,i,j)]);
}
return out;
})();
const hist=result.map(x=>x[3].H).reduce((a,b)=>a.map((x,i)=>x+b[i]),[0,0,0,0]);
if(result.length!==31 || hist.join()!=="0,68,1222,0")
 throw Error("third-starter census");
```
