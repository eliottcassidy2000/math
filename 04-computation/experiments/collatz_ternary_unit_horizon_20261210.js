// node collatz_ternary_unit_horizon_20261210.js [maximum-block-depth]
// All residues run in a single doubling cycle modulo 3^(j+1).
'use strict';
const K=typeof process==='undefined'?16:Number(process.argv[2]||16);
if(!Number.isInteger(K)||K<1||K>16)throw Error('choose block depth 1..16');
let dp=new Uint8Array([255,0,0]);
function halve(x,m){return (x+(x%2?m:0))/2}
const expected=[4,7,10,12,14,17,19,21,23,25,27,29,31,33,35,37];
for(let j=1;j<=K;j++){
    const q=dp.length,m=3*q,next=new Uint8Array(m);
    let z0=1,min=dp[1];
    for(let z=2;z<q;z++)if(z%3&&dp[z]<min){z0=z;min=dp[z]}
    const y0=halve(3*z0+1,m);
    let y=y0,cur=min+1,top=0,witness=0;
    for(let i=0;i<2*q;i++){
        const u=halve(y,m);
        const takeOdd=y%3===1&&((y-1)/3)%3!==0?dp[(y-1)/3]+1:255;
        cur=Math.min(cur+1,takeOdd);
        if(next[u])throw Error('doubling orbit repeats');
        next[u]=cur;y=u;
        if(cur>top){top=cur;witness=u}
    }
    if(y!==y0||next[y0]!==min+1||top!==expected[j-1])throw Error('block maximum '+j+' '+top);
    // Independent capped direct stripping: tests the recurrence in both directions
    // on every state through depth 7. 2*3^j is the exact universal cap on e.
    if(j<=7){
        for(let y=1;y<m;y++)if(y%3){
            let a=y,best=Infinity;
            for(let k=1;k<=Math.min(2*q,top);k++){
                a=2*a%m;
                if(a%3===1&&((a-1)/3)%3)best=Math.min(best,k+dp[(a-1)/3]);
            }
            if(best!==next[y])throw Error('explicit stripping');
        }
    }
    console.log('C_'+j+' = '+top+' (witness '+witness+' mod '+m+')');
    dp=next;
}
