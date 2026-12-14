const p=2521,o=1260,N=1260;
function pow(a,n,m){let r=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n&1)r=r*a%m;return r;}
const sq=new Uint8Array(p);for(let a=0;a<p;a++)sq[a*a%p]=1;
const R=Array.from({length:N},(_,i)=>{
 const n=i+8,a=pow(2,pow(2,n-1,o),p),c=pow(2,2*n+3,p),F=(a*a+1)%p;const b=new Uint8Array(p);
 for(let j=0,x=a+1;j<p;j++,x+=c){if(x>=p)x-=p;b[j]=sq[(x*x%p-F+p)%p];}return b;
});
const keep=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

const bank=[21,31,46,49,77,79,83,92,101,102,110,140,152,154,167,184,194,211,218,223,240,248,262,265,273,278,295,323,331,353,354,368,374,379,401,409,430,434,436,453,467,482,493,499,513,524,572,578,584,593,611,623,634,659,685,700,724,728,736,740,756,759,766,779,799,813,821,850,865,872,888,896,906,911,918,923,948,958,961,997,1020,1029,1039,1041,1043,1051,1076,1086,1115,1119,1143,1209,1235,1242,1244,1247,1248,1263,1281,1299,1305,1313,1327,1334,1336,1378,1380,1390,1401,1410,1420,1438,1440,1461,1493,1495,1513,1517,1534,1548,1571,1573,1581,1598,1606,1623,1625,1634,1655,1686,1704,1709,1712,1727,1744,1749,1763,1793,1802,1824,1828,1838,1899,1906,1910,1913,1921,1930,1931,1966,1969,1974,1977,1981,1991,2010,2021,2027,2034,2037,2042,2043,2047,2051,2073,2096,2110,2126,2131,2134,2138,2142,2156,2168,2183,2186,2198,2217,2234,2236,2255,2256,2273,2276,2286,2290,2298,2303,2312,2318,2321,2342,2345,2354,2369,2381,2388,2399,2426,2428,2440,2442,2446,2449,2454,2456,2475,2491,2493,2513,2520],minimum={};
if(bank.length!==211||new Set(bank).size!==211||keep.some(k=>!bank.includes(k)))throw Error('bank');
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){const a=i%4,b=j%4;if(a===b)continue;const k=[Math.min(a,b),Math.max(a,b)].join('/');let d=0;for(const z of bank)d+=R[i][z]^R[j][z];minimum[k]=Math.min(minimum[k]??Infinity,d);}
if(Object.entries(minimum).some(([k,v])=>v<(Number(k[2])-Number(k[0])===2?81:45)))throw Error('small');
console.log({small:minimum,size:bank.length});
{const p=274177,o=128,L=64;
const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
function pow(a,n,m){let z=1%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)z=z*a%m;return z;}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;

const rows=[];for(let j=0;j<64;j++){const n=j+8,a=pow(2,pow(2,n-1,o),p),c=pow(2,2*n+3,p),F=(a*a+1)%p,R=new Uint32Array(Math.ceil(p/32));for(let i=0,x=a+1;i<p;i++,x+=c){if(x>=p)x-=p;if(sq[(x*x%p-F+p)%p])R[i>>5]|=1<<(i&31);}rows.push(R);}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const omit=[0,257,95373],needs=[0,0,0,0];
if(omit.some(k=>keep.includes(k)))throw Error('large mandatory');
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>2)!==(j>>2)){
 let d=0;for(let k=0;k<rows[i].length;k++)d+=pop(rows[i][k]^rows[j][k]);for(const k of omit)d-=((rows[i][k>>5]^rows[j][k>>5])>>(k&31))&1;
 const r=(j-i)%4;needs[r]=Math.max(needs[r],136801-d);needs[(4-r)%4]=Math.max(needs[(4-r)%4],136801-d);
}
if(needs.join()!=='0,45,81,45')throw Error('large');
console.log({omit,needs});
}
