const assert=require('node:assert/strict');
const mod=(x,n)=>((x%n)+n)%n;
const key=(z,w,i,j,m)=>((((z<<3)|w)<<4|i)<<5|j)<<4|m;
const fields=x=>[x>>16&3,x>>13&7,x>>9&15,x>>4&31,x&15];
const seeds=[0,1,2,3].map(r=>[r,r*r,2*r**3-4*r+r*r,r**4-2*r*r,1<<r]);
let row=[new Set([0])];
const results={};
for(let n=1;n<=25;n++){
  const t=[],out=[];
  for(let p=0;p<=n;p++){
    const sign=p?1:-1,prev=row[p?p-1:p],next=new Set();
    for(const x of prev){
      const [z,w,i,j,m]=fields(x);
      for(const [Z,W,I,J,M] of seeds)next.add(key(mod(z+sign*Z,4),mod(w+sign*W,8),mod(i+sign*I,16),mod(j+sign*J,32),m|M));
    }
    t.push(next);
    out.push([new Set([...next].map(k=>k>>4)).size,new Set([...next].filter(k=>[7,11,13,14,15].includes(k&15)).map(k=>k>>4)).size,[...next].filter(k=>(k&15)===15).length]);
  }
  row=t; results[n]=out;
}

const expected={14:[[192,184,128],[216,216,192],[232,232,216],[240,240,224],[240,240,232],[240,240,240]],
15:[[208,200,144],[232,232,208],[248,248,232],[256,256,240],[256,256,248],[256,256,256]],
16:[[223,216,160],[244,244,224],[255,255,247],[256,256,252],[256,256,255],[256,256,256]],
17:[[236,232,176],[252,252,240],[256,256,256]],18:[[246,244,192],[255,255,252],[256,256,256]],19:[[252,252,208],[256,256,256]]};
for(const [n,out] of Object.entries(expected))assert.deepEqual(results[n].slice(0,out.length),out);
for(let p=0;p<=14;p++)assert.deepEqual(results[14][p][0]<=240,true);
for(let p=3;p<=12;p++)assert.deepEqual(results[15][p][1],256);
for(let p=5;p<=10;p++)assert.deepEqual(results[15][p][2],256);
assert.deepEqual(results[20][0],[255,255,223]);assert.deepEqual(results[21][0][1],256);
assert.deepEqual(results[24][0],[256,256,255]);assert.deepEqual(results[25][0],[256,256,256]);
console.log(JSON.stringify(expected));
