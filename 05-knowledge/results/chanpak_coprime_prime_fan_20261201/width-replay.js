
function profile(a){
 const n=a.length,N=1<<n,end=new Uint32Array(N*n),H=new Uint32Array(N);
 H[0]=1;
 for(let s=1;s<N;s++){
   for(let t=s;t;t&=t-1){const b=t&-t,j=31-Math.clz32(b),prev=s^b;let v=0;if(!prev)v=1;else for(let p=prev&~a[j];p;p&=p-1)v+=end[prev*n+31-Math.clz32(p&-p)];end[s*n+j]=v;H[s]+=v;}
 }
 let g=0;for(let s=0;s<N;s++)g+=H[s]*H[(N-1)^s];return [H[N-1],g];
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}

function assert(c){if(!c)throw Error("certificate failed");}
const boards=[
 [40,61,113,4,41,72,27], [12,101,72,50,103,5,41], [186,208,11,18,100,14,45,124],
 [28,57,2,36,12,21], [212,181,96,103,204,17,34,108],
 [44,61,112,4,41,72,27], [116,49,42,35,108,128,46,95]
];
for(const a of boards)for(let i=0;i<a.length;i++){
 assert(a[i] < (1<<a.length) && !(a[i]&(1<<i)));
 for(let j=i+1;j<a.length;j++)assert(((a[i]>>j)&1)+((a[j]>>i)&1)===1);
}
const expected=[[73,1028],[79,1184],[457,6712],[37,352],[389,5792],[73,1088],[457,6064]];
assert(JSON.stringify(boards.map(profile))===JSON.stringify(expected));
// Trial division uses only exactly represented integers here.
function prime(n){
 if(!Number.isSafeInteger(n)||n<2)return false;
 if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
assert(expected.every(([x])=>prime(x)));
const [H,G]=[0,1].map(i=>expected.slice(0,3).reduce((p,r)=>p*BigInt(r[i]),1n));
assert(H===2635519n && G===8169524224n && gcd(H,G)===1n);
const leaf=(h,g,j)=>h+(g<<BigInt(j));
const cover=[[3,1,2],[5,0,4],[7,2,3],[13,6,12],[17,6,8],[241,10,24]];
for(const [p0,r,m] of cover){
 assert(prime(p0)&&BigInt(p0)<H);
 const p=BigInt(p0);
 assert((4n*G-271129n*H)%p===0n&&(2n**BigInt(m)-1n)%p===0n);
 for(let j=0;j<24;j++)assert((leaf(H,G,j+2)%p===0n)===(j%m===r));
}
for(let j=0;j<24;j++)assert(cover.some(([,r,m])=>j%m===r));
function coprime(h,g,indices){
 let prod=h;
 for(const j of indices){const n=leaf(h,g,j);assert(gcd(n,prod)===1n);prod*=n;}
}
const six=[2,3,4,12,20,24];
coprime(H,G,six);
let period=1n;
for(const i of six)for(const j of six)if(j>i){
 const d=BigInt(j-i);
 period=period*d/gcd(period,d);
 assert(gcd(leaf(H,G,i),2n**d-1n)===1n);
}
assert(period===942480n);
const [h,g]=[0,1].map(i=>BigInt(expected[3][i]*expected[4][i]));
assert(h===14393n && g===2038784n && gcd(h,g)===1n && g===1024n*1991n && h+1991n===16384n);
coprime(h,g,[0,1,2,4,8,10,14,22]);
const changed=boards[0].slice();changed[0]^=1<<2;changed[2]^=1<<0;
assert(JSON.stringify(changed)===JSON.stringify(boards[5]));
const G1=1088n*1184n*6712n;
assert(gcd(H,G1)===1n && leaf(H,G,4)%7n===0n && leaf(H,G1,4)===138344150783n);
assert(prime(Number(leaf(H,G1,4))));
const G2=1028n*1184n*6064n;
assert(gcd(H,G2)===1n);
assert(JSON.stringify([4,6,12].map(j=>Number(leaf(H,G2,j))))===
       JSON.stringify([118095591167,472374458111,30231799281407]));
assert([4,6,12].every(j=>prime(Number(leaf(H,G2,j)))));
coprime(H,G2,[4,6,12]);

console.log("Verified: minimum cover and maximum width six, one-arc escape, equal-centre prime tripod, eight-leaf certificate.");
