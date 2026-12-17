'use strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
const combos=n=>{const a=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)a.push([0,i,j]);return a};
const cos2=[[2,0],[0,1],[1,0],[0,0],[-1,0],[0,-1],[-2,0],[0,-1],[-1,0],[0,0],[1,0],[0,1]];
function sign(a,b){if(!a)return Math.sign(b);if(!b||a*b>0)return Math.sign(a);return Math.sign(a)*Math.sign(a*a-3*b*b)}
const pats=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)if(new Set([x,y,z]).size===3&&x!==0){
const p=[x,y,z],E=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(p[i]!==j)E.push([i,j]);const c=E.map(([i,j])=>i+j===0?1:0);while(c.includes(0))for(let i=0;i<6;i++)if(c[i])for(let j=0;j<6;j++)if(i!==j&&(E[i][0]===E[j][0]||E[i][1]===E[j][1]))c[j]=-c[i];pats.push([E,c])}
for(const [u,v,w] of [[4,6,12],[4,12,6],[6,12,4]]){let strict=0,boundary=0,negative=0;
for(const A of combos(u))for(const B of combos(v))for(const [E,C] of pats)for(let g=1;g<w;g++)if(gcd(g,w)===1){let lo=1;
for(let s=1;s<u&&lo>=0;s++)for(let t=1;t<v&&lo>=0;t++)for(let k=1;k<w&&lo>=0;k++){
let a=0,b=0;for(let m=0;m<6;m++){const [i,j]=E[m],p=(s*A[i]*(12/u)+t*B[j]*(12/v))%12,p1=(p+k*g*(12/w))%12;a+=C[m]*(cos2[p][0]-cos2[p1][0]);b+=C[m]*(cos2[p][1]-cos2[p1][1])}lo=Math.min(lo,sign(a,b))}
if(lo>0)strict++;else if(lo===0)boundary++;else negative++;}
console.log(JSON.stringify({u,v,w,strict,boundary,negative}));}
