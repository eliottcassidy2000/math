const assert=require('node:assert/strict');
function gp(a,b,n){let x=1n,y=0n;for(let i=0;i<n;i++)[x,y]=[a*x-b*y,b*x+a*y];return [x,y];}
const B=90, f4=new Array(B+1).fill(0n),f8=f4.slice();
for(let a=-10;a<=10;a++)for(let b=-10;b<=10;b++){let n=a*a+b*b;if(n>B)continue;f4[n]+=gp(BigInt(a),BigInt(b),4)[0];f8[n]+=gp(BigInt(a),BigInt(b),8)[0];}
function e4(n){if(n===0)return 1n;if(n<0||!Number.isInteger(n))return 0n;let z=0n;for(let d=1;d<=n;d++)if(n%d===0)z+=BigInt(d)**3n;return 240n*z;}
const R=f4.map((_,j)=>(e4(j)-5n*e4(j/2)+16n*e4(j/4))/12n);
for(let n=0;n<=B;n++){
 const h=R.slice(0,n+1).reduce((x,y,j)=>x+y*f4[n-j],0n);assert.equal(h,f8[n]);
 if(n>0)assert(R[n]>0n);
}
function inv(a,m){let x=1n;for(let s=1n;s<m;s*=2n)if((a*x-1n)&s)x+=s;return x%m;}
function mod(x,m){return (x%m+m)%m;}
const row=[];
for(let m=8;m<=18;m++){let Q=1n<<BigInt(m),M=Q/256n;const D=new Set(),U=new Set();
 for(let v=0n;v<(M===1n?2n:M);v++){const y=mod(2n-256n*v*v*inv(1n+64n*v*v,M),Q);D.add(y);if(v&1n)U.add(y);}
 const C=x=>mod(x*x*x-3n*x,Q);assert.equal(new Set([...D].map(C)).size,D.size);
 for(let x of D)assert(D.has(C(x)));
 if(U.size){let start=[...U][0],x=C(start),len=1;while(x!==start){x=C(x);len++;}
 assert.equal(len,2**Math.max(0,m-11));assert.equal(len,U.size);}
 row.push([m,D.size,U.size]);
 if(m===10)assert.equal([...D].join(),'2,770');
}
let roots=0,S=0n;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let x of [-1n,1n])for(let y of [-1n,1n]){
 let a=0n,b=0n;if(i===0)a=x;if(i===1)b=x;if(j===1)b=y;S+=256n*gp(a,b,8)[0];roots++;
}
for(let i=0;i<256;i++){let n=0;for(let x=i;x;x&=x-1)n++;if(n%2)continue;roots++;S+=gp(i&1?1n:-1n,i&2?1n:-1n,8)[0];}
assert.equal(roots,240);assert.equal(S/256n,120n);
let px=gp(2n,1n,8);assert.equal(px[0],-527n);assert.equal(px[1],-336n);
console.log('E4 combination checked through q^90; E8 root moment = '+S/256n+'; p=5 real trace -1054/625');
console.log('precision / admissible traces / odd-parameter cycle length',row);
