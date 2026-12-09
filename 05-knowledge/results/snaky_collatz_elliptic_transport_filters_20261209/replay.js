"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const val=(x,p)=>{x=x<0n?-x:x;let r=0;while(x&&x%p===0n){x/=p;r++}return r};
function word(s){let d=1n,a=1n,b=0n;for(const w of s){if(w==='1'){a*=3n;b=3n*b+d}d*=2n}return {a,b,d}}
function check(p,start){
 let w='0'.repeat(6)+'1'.repeat(6)+'0'.repeat(12),v='1'.repeat(6)+'0'.repeat(18);
 for(let j=0;j<=7;j++){
  const A=word(w),B=word(v);
  assert(A.a===B.a&&A.d===B.d&&val(A.b-B.b,p)===start+j,'exact switch depth');
  assert(w[0]!==v[0]&&A.a<A.d&&A.a+A.b<A.d&&B.a+B.b<B.d,'unchanged binary split and contraction');
  [w,v]=[w+v,v+w];
 }}
check(19n,1);check(7n,2);
console.log(JSON.stringify({prime19:'depths 1–8',prime7:'depths 2–9'}));