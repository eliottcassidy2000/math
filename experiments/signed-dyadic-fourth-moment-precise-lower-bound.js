const assert=require('node:assert/strict');
const mod=(x,n)=>(x%n+n)%n;
const key=(z,w,i,j)=>((((z<<4)|w)<<5|i)<<6)|j;
const hash=(z,w,u,v)=>key(mod(z,8),mod(w,16),mod(2*u-4*z+w,32),mod(v-2*w,64));
const unpack=x=>[x>>15&7,x>>11&15,x>>6&31,x&63];
const R=Array.from({length:8},(_,r)=>[r,r*r,2*r**3-4*r+r*r,r**4-2*r*r]);
let row=[new Set([0])];
const holes=[];
for(let N=1;N<=25;N++){
  const t=[];
  for(let p=0;p<=N;p++){
    const sign=p?1:-1,b=new Set();
    for(const x of row[p?p-1:0]){
      const [a,c,d,e]=unpack(x);
      for(const [z,w,i,j] of R)b.add(key(mod(a+sign*z,8),mod(c+sign*w,16),mod(d+sign*i,32),mod(e+sign*j,64)));
    }
    t.push(b);
  }
  row=t;
  if(N===16){
    assert.equal(t[3].size,4080);assert.equal(t[4].size,4095);
    const m3=hash(1,7,3,19),m4=hash(4,4,8,20);
    assert(!t[3].has(m3));assert(!t[4].has(m4));holes.push(m3,m4);
  }
  if(N===17){
    assert.equal(t[3].size,4096);assert.equal(t[4].size,4096);
    assert(t[3].has(holes[0]));assert(t[4].has(holes[1]));
  }
  if(N===24)assert.equal(row[0].size,4095);
  if(N===25){assert.equal(row[0].size,4096);assert(holes.every(x=>row[0].has(x)));}
  if([15,16,17,18,19,24,25].includes(N))console.log([N,t.slice(0,Math.floor(N/2)+1).map(k=>k.size)]);
}
