// node replay.mjs
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const mod=(a,m)=>((a%m)+m)%m;
const entry=(k,j)=>k===0?1:1+k*j+(k-1)*j*(j-1)/2;
const H=n=>Array.from({length:n+1},(_,k)=>entry(k,n-k)).reduce((a,b)=>a+b,0);
const D=n=>Array.from({length:(n>>1)+1},(_,k)=>entry(k,n-2*k)).reduce((a,b)=>a+b,0);
assert(String(Array.from({length:10},(_,n)=>H(n)))==='1,2,4,8,16,31,57,99,163,256','H');
assert(String(Array.from({length:16},(_,n)=>D(n)))==='1,1,2,3,5,8,13,21,33,51,76,111,157,218,295,393','D');
const formula=(m,odd)=>odd?m**4n-m**3n+5n*m*m+7n*m+6n:m**4n-3n*m**3n+8n*m*m+6n;
for(let n=0;n<400;n++) assert(BigInt(D(n))*6n===formula(BigInt(n>>1),n%2),'quasi-polynomial');
const m=1155n,squares=new Set(Array.from({length:Number(m)},(_,j)=>Number(BigInt(j*j)%m)));
const hits=[];
for(let n=0;n<=1000000;n++){
  const d=formula(BigInt(n>>1),n%2)/6n,x=8n*d+1n;
  if(!squares.has(Number(x%m)))continue;
  let r=BigInt(Math.floor(Math.sqrt(Number(x))));
  while(r*r>x)r--;
  while((r+1n)**2n<=x)r++;
  if(r*r===x)hits.push([n,String(d),String((r-1n)/2n)]);
}
assert(hits.map(x=>x[0]).join(',')==='0,1,3,7,21,99','finite triangular hits');
function proj(a,b,c){return [a-c,b-c].join(',');}
const cube=new Set,oct=new Set;
for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++){
  if(Math.min(a,b,c)>=0&&Math.max(a,b,c)===2)cube.add(proj(a,b,c));
  if(Math.abs(a)+Math.abs(b)+Math.abs(c)<=2&&mod(a+b+c,2)===0)oct.add(proj(a,b,c));
}
assert(cube.size===19&&oct.size===19&&[...cube].every(x=>oct.has(x)),'19-point projection');
for(let e=1,p=11;e<=4;e++,p*=11){
  const inv4=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===1);
  const f=x=>mod((x*x-29)*inv4,p);
  const cycles=new Map;
  for(let x=0;x<p;x++) if([4,5,10].includes(x%11)){
    let y=x, r=0;do{y=f(y);r++;assert(r<=p,'must return');}while(y!==x);
    let a=0, w=x-({4:-7,5:5,10:-1}[x%11]);while(a<e&&w%11===0){a++;w/=11;}
    assert(r===(a>=e?3:15*11**Math.max(0,e-a-1)),'period');
    cycles.set(r,(cycles.get(r)||0)+1);
  }
  console.log('period counts mod',p,Object.fromEntries(cycles));
}
console.log('triangular hits',hits);
