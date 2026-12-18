const a=[-50,-38,-13,-7,24,33,51], n=95, N=103, pairs=[[23,1],[31,61],[41,409],[47,563],[103,7454933],[107,166295119]];
function need(b){if(!b)throw Error('failed');}
const p=Array(N).fill(0n); for(const x of a){p[51+x]++;p[51-x]--;}
need(p.filter(Boolean).length===14 && p.every(x=>x>=-1n&&x<=1n));
let q=p;for(let j=0;j<7;j++){const b=q.slice(1);for(let k=b.length-2;k>=0;k--)b[k]+=b[k+1];need(q[0]+b[0]===0n);q=b;}
need(q.length===n+1&&q[n]===1n);
function mulX(a){const y=a[n-1],b=[0n,...a.slice(0,-1)];for(let k=0;k<n;k++)b[k]-=q[k]*y;return b;}
function det(M){let prev=1n,sign=1n;for(let i=0;i<n-1;i++){if(!M[i][i]){const j=M.findIndex((a,j)=>j>i&&a[i]);if(j<0)return 0n;[M[i],M[j]]=[M[j],M[i]];sign=-sign;} const x=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)M[j][k]=(M[j][k]*x-M[j][i]*M[i][k])/prev;prev=x;}return sign*M[n-1][n-1];}
function res(s){let r=Array(n).fill(0n),x=r.slice();x[0]=1n;for(let j=0;j<s;j++){for(let k=0;k<n;k++)r[k]+=x[k];x=mulX(x);}const m=[];for(let j=0;j<n;j++){m.push(r);r=mulX(r);}return det(m);}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
let sites=[0,1];for(const [s,r] of pairs){need(prime(s));need(r===1||(prime(r)&&r!==s&&(r-1)%s!==0));need(res(s)===BigInt(r)**2n);sites.push(...sites.map(x=>x+s));}
need(new Set(sites).size===128 && Math.max(...sites)===353);
console.log('All six resultants and both supports verified.');