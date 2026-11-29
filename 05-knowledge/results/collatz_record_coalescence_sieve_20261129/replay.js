"use strict";
const assert = (x, m = "assertion failed") => { if (!x) throw Error(m); };
const p = Array.from({length: 21}, (_, i) => 3**i);
let D = [new Map([[0, 0]])];
const advance = (d,j) => {
  const e = Array.from({length:j+2}, () => new Map());
  function insert(h,c) {
    const r = c % p[h];
    if(c > (e[h].get(r) ?? -1)) e[h].set(r,c);
  }
  d.forEach((row,h) => { for(const c of row.values()) {
    insert(h,c); insert(h+1,3*c+2**j);
  }});
  return e;
};
function trace(n,j) {
  let y=n, o=0;
  for(let i=0;i<j;i++) {
    if(y%2) { y=(3*y+1)/2; o++; } else y/=2;
  }
  const a=2**j*y;
  assert(Number.isSafeInteger(a));
  return {y,o,a};
}
function witness(n,j,d,cross) {
  const {y,o,a}=trace(n,j);
  if(y<=2) return null;
  for(let h=o;h<=(cross ? j : o);h++) {
    const c=d[h].get(a%p[h]);
    if(c===undefined) continue;
    const m=(a-c)/p[h];
    assert(m>0 && Number.isSafeInteger(m));
    if(m<n) return {m,o,h,y};
  }
  return null;
}
const saved=[];
for(let j=0;j<=20;j++) {
  if(j) D=advance(D,j-1);
  saved.push(D);
  if(![8,12,16,20].includes(j)) continue;
  let equal=0, mixed=0, oddSame=0, oddMixed=0, first=null;
  for(let n=2**j;n<2**(j+1);n++){
    const w=witness(n,j,D,false);
    if(w) continue;
    equal++; if(n%2) oddSame++;
    const v=witness(n,j,D,true);
    if(v) { if(!first && n%2) first={n,...v}; continue; }
    mixed++; if(n%2) oddMixed++;
  }
  assert(equal===D.reduce((s,row)=>s+row.size,0));
  console.log({j,equal,mixed,oddSame,oddMixed,first});
}
let record=-1,count=0,checks=0,last;
function total(n) {
  let t=0;
  while(n!==1) {
    n=(n%2) ? 3*n+1 : n/2; t++;
    assert(Number.isSafeInteger(n) && t<=2500);
  }
  return t;
}
for(let n=1;n<=1e6;n++){
  const t=total(n);
  if(t<=record) continue;
  record=t; count++; last=[n,t];
  for(let j=1;j<=Math.floor(Math.log2(n));j++){
    assert(witness(n,j,saved[j],true)===null, 'false rejection at '+n);
    checks++;
  }
}
assert(count===44 && last.join(',')==='837799,524');
console.log({count,checks,last});
