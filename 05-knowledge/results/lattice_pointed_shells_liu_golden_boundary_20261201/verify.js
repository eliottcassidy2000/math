const assert=(x)=>{if(!x)throw Error("assertion failed")};
const odd=x=>x.toString(2).split('1').length%2===0;
function profile(c){
 const types=c.flatMap((m,i)=>Array(m).fill(i)), W=Array.from({length:8},(_,u)=>types.map(j=>+odd(j&u)));
 return {weights:W.map(r=>r.reduce((a,b)=>a+b,0)),W,types};
}
const data=[[0,0,2,2,2,2,2,2],[0,1,1,2,1,2,2,3]].map(profile);
const hist=(d,w)=>d.types.map((j,i)=>d.W.reduce((a,r,u)=>a+(d.weights[u]===w?r[i]:0),0));
for(const d of data) {
 assert([...d.weights].sort((a,b)=>a-b).join()==='0,6,6,6,6,8,8,8');
 assert([...new Set(d.W.flatMap((r,u)=>u?r.map((x,i)=>x?i:-1):[]))].filter(x=>x>=0).length===12);
 assert(d.W.slice(1).every((r,i)=>d.W.slice(i+2).every(s=>r.some((a,j)=>a&&s[j]))));
}
assert(hist(data[0],6).every(x=>x===2)&&hist(data[0],8).every(x=>x===2));
assert(new Set(hist(data[1],6)).size===3);
function shells(n,B){
 const map={};
 function go(x,i,s,z){
  if(i===n){
   if(!s||!(z===0||z===((1<<n)-2)))return;
   const L=map[s]??=Array(n).fill(0);
   x.forEach((u,j)=>L[j]+=u*u);return;
  }
  for(let a=-Math.floor(Math.sqrt(B-s));a<=Math.floor(Math.sqrt(B-s));a++)
   go([...x,a],i+1,s+a*a,z+((a&1)<<i));
 }
 go([],0,0,0);return map;
}
const s=shells(10,9);
assert(Object.keys(s).join()==='4,8,9');
assert(s[4].every(x=>x===8)&&s[8].every(x=>x===144)&&s[9][0]===0&&s[9].slice(1).every(x=>x===512));
const p=10n**12n;
function isqrt(n){
 if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b=(a+n/a)>>1n;
 while(b<a){a=b;b=(a+n/a)>>1n}return a;
}
const rat=(a,b=1n)=>[p*a/b,(p*a+b-1n)/b];
const root=(a,b=1n)=>{const s=isqrt(p*p*a/b);return [s,s+1n]};
const add=(u,v)=>[u[0]+v[0],u[1]+v[1]];
const mult=(u,v)=>[u[0]*v[0]/p,(u[1]*v[1]+p-1n)/p];
const div=(u,v)=>[u[0]*p/v[1],(u[1]*p+v[0]-1n)/v[0]];
const a=root(2501n,100n), b=root(1601n,100n);
const r=[div(rat(495n,1000n),a),div(rat(396n,1000n),b),rat(1n,1000n)].reduce(add);
const V=[root(16000001n,1000000n),root(25000001n,1000000n),rat(99n,1000n)].reduce(add);
const U=[root(16901n,400n),root(19601n,400n),root(26n,100n)].reduce(add);
const left=div(V,r),right=div(mult(mult(mult(rat(20n),a),b),U),rat(12202n,100n));
assert(left[0]>rat(45735n,1000n)[1]&&left[1]<rat(45736n,1000n)[0]);
assert(right[0]>rat(45951n,1000n)[1]&&right[1]<rat(45952n,1000n)[0]);
console.log("Verified 8/144/512 moments, the equal-theta code profiles, and strict rational bounds for Liu's example.");