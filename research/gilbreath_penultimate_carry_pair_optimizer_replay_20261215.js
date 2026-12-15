const pc=x=>x.toString(2).replace(/0/g,"").length;
let checked=0;
for(let k=2;k<=9;k++){const N=2**k,M=N/4,T=3**(k-2),F=new Int32Array(N);
for(let u=0;u<N;u++){let s=[];for(let j=0;j<=u;j++){let holes=!(u&1)&&u>=N/2&&(j&1)&&j<N/2;let w=(u-N/2)>>1,v=(j-1)>>1;if(!holes||(w&v)!==w)s.push(j);}
for(let a=0;a<s.length;a++)for(let b=0;b<a;b++)F[s[a]-s[b]]++;}
const A=d=>Array.from({length:Math.min(d,M)},(_,v)=>2**pc(v)).reduce((a,b)=>a+b,0);
const P=d=>Array.from({length:Math.max(0,M-d)},(_,v)=>2**pc(v&(v+d))).reduce((a,b)=>a+b,0);
for(let h=1;h<N;h++){const B=(N-h)*(N-h+1)/2;const val=B-2*T+2*A(h>>1)+(h%2?0:P(h>>1));if(F[h]!==val)throw Error("overlap");if(h>=3&&F[h]>=F[2])throw Error("optimizer");checked++;}
if(F[2]-F[1]!==((3**(k-2)+5-2*N)/2))throw Error("threshold");
if(k===8){const total=N*(N+1)/2-T;if(2*total-F[1]!==33152||2*total-F[2]!==33041)throw Error("example");}
}
console.log({checked});
