'use strict';

function times(a,b,m,k){let z=0;const poly=(1<<m)|(1<<k)|1;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&(1<<m))a^=poly;}return z;}
function order(m,k){let a=1;const N=(1<<m)-1;for(let i=1;i<=N;i++){a=times(a,2,m,k);if(a===1)return i;if(a===0)return 0;}return -1;}
for(let m=2;m<=16;m++){let a=[];for(let k=1;k<m;k++)if(order(m,k)===(1<<m)-1)a.push(k);console.log([m,a]);}
