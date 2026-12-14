const masks={3:0xb,4:0x13,5:0x25,6:0x43,7:0x83,8:0x11b,9:0x211,10:0x409};
for(const [r0,poly] of Object.entries(masks)){
 const r=+r0,N=1<<r;
 function mul(x,y){let p=0;while(y){if(y&1)p^=x;y>>=1;x<<=1;if(x&N)x^=poly;}return p;}
 for(let x=1;x<N;x++){let a=1;for(let i=0;i<N-1;i++)a=mul(a,x);if(a!==1)throw Error('nonfield '+r);}
 const points=Array.from({length:N},(_,x)=>x|(mul(mul(x,x),x)<<r));
 const seen=new Set();
 for(let i=0;i<N;i++)for(let j=0;j<i;j++){const s=points[i]^points[j];if(!s||seen.has(s))throw Error('collision '+r);seen.add(s);}
 console.log({r,degree:2*r,allUnorderedPairSums:seen.size});
}
