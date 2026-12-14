const p=274177,o=128,L=64;
const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
function pow(a,n,m){let z=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)z=z*a%m;return z;}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;

const rows=[];for(let j=0;j<64;j++){const n=j+8,a=pow(2,pow(2,n-1,o),p),c=pow(2,2*n+3,p),F=(a*a+1)%p,R=new Uint32Array(Math.ceil(p/32));for(let i=0,x=a+1;i<p;i++,x+=c){if(x>=p)x-=p;if(sq[(x*x%p-F+p)%p])R[i>>5]|=1<<(i&31);}rows.push(R);}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const lists=[
 [136721,[0,241015,243830]],
 [136720,[0,149404,1028,273107,221904,81613,211140]],
 [136719,[0,221392,235206,31959,52273,217668,257729,13837,65077,273920]],
];
const pair=[];for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let d=0;for(let k=0;k<rows[i].length;k++)d+=pop(rows[i][k]^rows[j][k]);pair.push([i,j,d]);}
for(const [target,omit] of lists){
 if(omit.some(x=>keep.includes(x))||new Set(omit).size!==omit.length)throw Error('retained read');
 let m=Infinity;for(const [i,j,d] of pair){let z=d;for(const x of omit)z-=((rows[i][x>>5]^rows[j][x>>5])>>(x&31))&1;m=Math.min(m,z);}
 if(m!==target)throw Error(JSON.stringify({target,m}));
}
console.log(lists.map(([d,o])=>[d,o.length,274177-o.length]));