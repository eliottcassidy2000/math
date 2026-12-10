// node collatz_ternary_lookahead_potential_20261210.js
'use strict';
const M=177147, states=[], offers=new Int32Array(M*36).fill(-1);
for(let y=1;y<M;y++)if(y%3){
    states.push(y);
    for(let b=0;b<3;b++){
        let x=y+b*M;
        for(let e=1;e<=12;e++){
            x=2*x%(3*M);
            if(x%3===1&&((x-1)/3)%3)offers[y*36+b*12+e-1]=(x-1)/3;
        }
    }
}
let d=new Int32Array(M), t=new Int32Array(M);
const phi=new Int32Array(M).fill(30000);
function successive(i){
    for(let y of states){
        if(i>=71&&i<83)phi[y]=Math.min(phi[y],6*d[y]-13*(i-71));
        let worst=0;
        for(let b=0;b<3;b++){
            let best=30000, offset=y*36+b*12;
            for(let j=0;j<12;j++){
                const z=offers[offset+j];if(z>=0)best=Math.min(best,j+1+d[z]);
            }
            worst=Math.max(worst,best);
        }
        t[y]=worst;
    }
    [d,t]=[t,d];
}
for(let i=0;i<83;i++)successive(i);
let lo=30000,hi=-30000,checks=0;
for(let y of states){
    lo=Math.min(lo,phi[y]);hi=Math.max(hi,phi[y]);
    for(let b=0;b<3;b++){
        let found=false;
        for(let e=1;e<=12;e++){
            const z=offers[y*36+b*12+e-1];
            if(z>=0&&6*e+phi[z]<=13+phi[y]){found=true;break}
        }
        if(!found)throw Error('uncertified state '+y+' lift '+b);
        checks++;
    }
}
console.log(JSON.stringify({lo,hi,width:hi-lo,checks}));
