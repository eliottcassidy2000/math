'use strict'; 
// Node.js. Boundary calculation in F5; all exponents and restrictions explained in the companion proof.
const c=4, D=113;
const red=n=>((n%5)+5)%5, neg=n=>n%2?-1:1;
const Bdummy=[];const B=Array.from({length:114},(_,i)=>{let b=[1];if(i){for(let j=1;j<i;j++)b.push(red((Bdummy[i-1][j-1]||0)+(Bdummy[i-1][j]||0)));b.push(1);}Bdummy.push(b);return b;});

const bin=(n,k)=>k<0||k>n?0:B[n][k];
const A=h=>Math.max(0,Math.ceil((75-5*h)/2));
function rank(A){if(!A.length)return 0;let r=0;for(let j=0;j<A[0].length&&r<A.length;j++){let k=r;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;[A[r],A[k]]=[A[k],A[r]];let z=1;while(red(A[r][j]*z)!==1)z++;for(let i=r+1;i<A.length;i++)if(A[i][j]){const v=red(A[i][j]*z);for(let l=j;l<A[i].length;l++)A[i][l]=red(A[i][l]-v*A[r][l]);}r++;}return r;}
function go(k,second=false){const n=D-5*k, C=[];
for(let i=0;i<=k;i++)for(let a=A(i);a<=n-A(k-i);a++)C.push((h,l)=>red(bin(a,l)*neg(a-l+i-h)*bin(i,h)));
// Q_X=x^25 y^38 s^25; Q_Y=x^38 y^25 s^25. Their first-tail replacements are -c*y^38*s^25*a^10 and -c*x^38*s^25*b^10.
// The Q_X also compensates the collapsing U-tail coefficient by +c Q_X/s^25 in the shear chart.
if(second){
C.push((h,l)=>red((l===25?-c*bin(10,h)*neg(10-h):0)+(h===10?c*bin(25,l)*neg(25-l):0)));
C.push((h,l)=>red(h===0?-c*bin(38,l-25)*neg(38-(l-25)):0));
}
const M=[];for(let h=0;h<=k;h++)for(let l=0;l<Math.min(A(h),n+1);l++)M.push(C.map(f=>f(h,l)));
return [C.length,rank(M)];}
const vals=Array.from({length:16},(_,k)=>[k,...go(k)]);const special=go(10,true);
console.log(JSON.stringify({vals,special}));
if(vals.some(([,n,r])=>n!==r)||special[0]!==special[1])throw Error('survivor');
