'use strict';
const check=(p,m)=>{if(!p)throw Error(m)};
const word=n=>[...n.toString(2)].reverse().join('');
const num=w=>BigInt('0b'+[...w].reverse().join(''));
const step=n=>n%2n?(3n*n+1n)/2n:n/2n;
const ones=w=>[...w].filter(x=>x==='1').length;
const order=w=>w.length+2*ones(w);
function sweep(w) {
 if(w==='1')return w;
 if(w[0]==='0')return w.slice(1);
 let c=2,out='';
 for(const b of w.slice(1)){const t=3*Number(b)+c;out+=(t&1);c=t>>1;}
 return out+['','1','01'][c];
}
for(let n=2n;n<=20000n;n++)check(num(sweep(word(n)))===step(n),'carry sweep');
function deck(w,r){
 let p=Array(1<<(r+1)).fill(0n);p[1]=1n;
 // k in [2^j,2^(j+1)) encodes the leading 1 marker and then j data bits.
 for(const b of w)for(let k=(1<<r)-1;k>=1;k--)p[2*k+Number(b)]+=p[k];
 return p;
}
let u='0',v='1';
for(let r=1;r<=9;r++){
 [u,v]=[u+v,v+u];
 const a=u+'1',b=v+'1',x=deck(a,r),y=deck(b,r);
 check(x.every((c,i)=>c===y[i]),'same ordered subsequence bank');
 if(r>=2)check(order(a)===order(b)&&order(sweep(a))===order(a)-1&&order(sweep(b))===order(b)+1,'opposite successor orders');
}
for(let k=1;k<=128;k++){
 let n=0n;for(let i=0;i<k;i++)n+=1n<<BigInt(3*i);
 check(ones(word(n))===k&&ones(word(step(n)))===2*k-1,'linear triangle separation');
}
for(let r=1;r<=20;r++){
 const ell=Math.ceil(r*Math.log2(1.5))+2, m=1n<<BigInt(ell);
 let q=1n,a=3n**BigInt(r);
 while(a*q%m!==1n)q+=2n;
 const start=(q<<BigInt(r))-1n;
 let after=start;for(let i=0;i<r;i++){check(after%2n===1n,'odd run');after=step(after);}
 for(let j=0;j<ell;j++){check(after%2n===0n,'even-run guard');after=step(after);}
 check(2n*after<start,'shorter certified return');
}
console.log('Carry rules, Thue–Morse deck twins, triangle edit gaps, and guarded length descents checked.');
