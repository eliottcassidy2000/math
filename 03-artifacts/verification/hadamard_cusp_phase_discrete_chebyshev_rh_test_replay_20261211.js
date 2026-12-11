const assert=require('node:assert/strict');
function lnf(m){let z=0;for(let k=2;k<=m;k++)z+=Math.log(k);return z;}
function lgammaHalf(m){ // log Gamma((m+1)/2)
 if(m%2===1)return lnf((m-1)/2);
 const k=m/2;return lnf(2*k)-k*Math.log(4)-lnf(k)+0.5*Math.log(Math.PI);
}
for(const j of [8,16,32,64,128,256,512]){
 const m=j*j,L=2*j+1,rate=(lnf(m)-lgammaHalf(m)-m*Math.log(L/4)-Math.log(2))/m;
 console.log(j,m,rate.toFixed(8));
 if(j>=32)assert(rate>0.5);
}
for(let m=2;m<=60;m++)for(let i=0;i<=128;i++){
 const x=-1+2*i/128;
 let product=1;
 for(let j=0;j<m;j++)product*=2*(x-Math.cos(Math.PI*(j+0.5)/m));
 assert(Math.abs(product-2*Math.cos(m*Math.acos(x)))<1e-9);
}
console.log('Verified the nodal product on 7611 cases.');