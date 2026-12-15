const assert=require('node:assert/strict');
const space=(S,v)=>[...new Set([...S,...S.map(s=>s^v)])].sort((a,b)=>a-b);
const mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&16)a^=19;}return s;};
const all=[...Array(8).keys()];
const subs=[[0]];
for(let j=0;j<subs.length;j++)for(const v of all){
  const u=space(subs[j],v);if(!subs.some(s=>String(s)===String(u)))subs.push(u);
}
const H=subs.filter(S=>S.length===4);assert.equal(H.length,7);
const prod=(V,A)=>V.flatMap(v=>A.map(a=>mul(v,a))).reduce(space,[0]);
const sum=(V,W)=>W.reduce(space,V);
let families=0, failures=0;
for(let a=0;a<16;a++)for(let b=a;b<16;b++){
  const A=space(space([0],a),b); if(A.length===1)continue;
  const P=prod(all,A), rows=[];
  for(const U of subs) {
    if(prod(U,A).length===P.length)continue;
    if(!all.some(v=>prod(space(U,v),A).length===P.length))continue;
    let bad=0;
    H.forEach((W,j)=>{if(prod(sum(U,W),A).length<P.length)bad|=1<<j;});
    rows.push({bad,represented:H.findIndex(W=>String(W)===String(U))});
  }
  for(let mask=0;mask<(1<<rows.length);mask++){
    let failed=0,represented=0;
    rows.forEach((row,j)=>{if(mask&(1<<j)){failed|=row.bad;if(row.represented>=0)represented|=1<<row.represented;}});
    assert.equal(failed===127,represented===127&&H.every(W=>prod(W,A).length<P.length));
    families++;if(failed===127)failures++;
  }
}
console.log({families,failures});
