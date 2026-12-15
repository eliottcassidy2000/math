const r=(()=>{const z=[0,0,1,3,6,2,7,2,6,3,1,0,0],B=[0];for(const v of z)B.push(B.at(-1)+v);
const M=(a,p)=>(a%p+p)%p;
function prime(q){for(let k=2;k*k<=q;k++)if(q%k===0)return false;return true}
function sc(x){let v=[];if(x<0){v.push(-1);x=-x}for(let p=2;p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e^=1}if(e)v.push(p)}return v}
const menus=[],generics=new Set(),qs=new Set();
const pairs=[];
for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)for(const h of [-2,2])for(const g of [-2,2]){
 const rows=B.map((_,k)=>[2*((j-i)*(B[k]-B[i])-(k-i)*(B[j]-B[i])),(j-i)*h+(k-i)*(g-h)]);
 for(const [A,D] of rows)for(const n of [A,D,D-(j-i)*2,D+(j-i)*2])for(const q of scFull(n))if(q>13)qs.add(q);
 pairs.push({i,j,h,g,rows});
}
function scFull(x){x=Math.abs(x);let v=[];for(let p=2;x>1&&p<=x;p++)if(x%p===0){v.push(p);while(x%p===0)x/=p}return v}
for(const {i,j,rows} of pairs){
 let mask=0,good=true, piv=new Map();
 for(let k=0;k<14;k++){
  const [A,D]=rows[k];
  if(!A){if(!D){good=false;break}for(const e of [-2,2])if(D===(j-i)*e)mask|=1<<(2*k+(e===2));continue}
  if(!D)continue;
  let s=new Set(sc(A*D)),rhs=1;
  while(s.size){const p=Math.min(...s);if(!piv.has(p)){piv.set(p,[s,rhs]);break}let [t,b]=piv.get(p);rhs^=b;for(const n of t)if(s.has(n))s.delete(n);else s.add(n)}
  if(!s.size&&rhs){good=false;break}
 }
 if(good)generics.add(mask);
}
for(const q of [...qs].sort((a,b)=>a-b)){
 let qr=new Uint8Array(q);for(let u=1;u<q;u++)qr[M(u*u,q)]=1;
 const inv=new Int32Array(q);for(let a=1;a<q;a++)for(let b=1;b<q;b++)if(M(a*b,q)===1){inv[a]=b;break}
 const seen=new Set();
 for(const {i,j,rows} of pairs){
 let bad=false,mask=0;
 for(let k=0;k<14;k++){
 const A=M(rows[k][0],q),D=M(rows[k][1],q);
 if(A?qr[M(D*inv[A],q)]:D===0){bad=true;break}
 if(!A)for(const e of [-2,2])if(M(D-(j-i)*e,q)===0)mask|=1<<(2*k+(e===2));
 }
 if(!bad&&!seen.has(mask)){seen.add(mask);menus.push([q,mask])}
 }
}
return {B,qs:[...qs].sort((a,b)=>a-b),menus,generics:[...generics]};})();
const pc=x=>x.toString(2).replaceAll("0","").length;
const masks=[...new Set([...r.generics,...r.menus.map(([,m])=>m)])];
const triple=masks.filter(m=>pc(m)===3);
if(JSON.stringify(r.qs)!=="[17,19,23,31,41,53]"||r.generics.length!==86||r.menus.length!==3||Math.max(...masks.map(pc))!==3||triple.length!==6)throw Error("census");
let covered=0;for(const m of triple){if(covered&m)throw Error("overlapping triples");covered|=m}
const outside=((1<<28)-1)^covered;
for(const i of [13,14])if(!(outside>>i&1)||masks.some(m=>(m>>i&1)&&pc(m&outside)>1))throw Error("missing isolates");
const W=[[2647,[[6,2],[13,-2]]],[1489,[[0,-2],[7,-2]]],[317,[[5,-2],[8,2]]],[1319,[[1,-2],[2,-2]]],[1103,[[1,2],[9,-2]]],[439,[[2,2],[11,-2]]],[1607,[[4,2],[12,-2]]],[71,[[3,-2],[4,-2]]],[1511,[[11,2],[12,2],[13,2]]],[191,[[0,2],[9,2],[10,2]]],[283,[[6,-2],[8,-2],[10,-2]]],[307,[[3,2],[5,2],[7,2]]]];
let acc=0;const seen=new Set();
const mod=(x,q)=>(x%q+q)%q;
for(const [q,S] of W){
 if(q<=13||seen.has(q))throw Error("bad guard"); for(let p=2;p*p<=q;p++)if(q%p===0)throw Error("nonprime guard");seen.add(q);
 const [[i,h],[j,g]]=S;
 for(let u=1;u<q;u++){
 const row=k=>mod(2*((j-i)*(r.B[k]-r.B[i])-(k-i)*(r.B[j]-r.B[i]))*u*u-(j-i)*h-(k-i)*(g-h),q);
 if(!r.B.every((_,k)=>row(k)!==0)||!S.every(([k,e])=>row(k)===mod(-(j-i)*e,q)))throw Error("invalid witness");
 }
 for(const [k,h1] of S){const bit=1<<(2*k+(h1===2));if(acc&bit)throw Error("double assigned slot");acc|=bit}
}
if(acc!==((1<<28)-1)||W.length!==12)throw Error("cover");
console.log(JSON.stringify({exceptional:r.qs,genericMenus:r.generics.length,specialMenus:r.menus.length,threeSlotMenus:triple.length,isolated:["6:+2","7:-2"],guards:W.length}));
