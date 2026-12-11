// node: build all line patches and verify their point loads.
const poly={3:11,5:37,7:131};
function mul(a,b,r){let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&(1<<r))a^=poly[r]}return s}
function make(r,l){
 if(r%2===0){
  let lines=[],seen=new Set();for(let a=1;a<2**r;a++){
   if(seen.has(a))continue;let b=0;
   for(let i=0;i<r;i+=2){let x=(a>>i)&3;b|=([0,2,3,1][x]<<i)}
   let L=[a,b,a^b];for(const p of L)seen.add(p);for(let k=0;k<l;k++)lines.push(L);
  }return lines
 }
 if(r===3){
  let A=[];for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if(b<(a^b))A.push([a,b,a^b]);
  return Array.from({length:Math.floor(l/3)},()=>A).flat().concat(l%3===1?[A[0]]:l%3===2?A.filter(L=>!L.includes(1)):[]);
 }
 const n=r-2,L=make(n,l);
 for(let a=0;a<2**n;a++)for(let j=0;j<l;j++)L.push([1,2,3].map(x=>(x<<n)^mul(a,x,n)));
 return L
}
let checked=0;
for(let r=2;r<=9;r++)for(let l=0;l<=12;l++){
 const L=make(r,l);let load=new Uint16Array(2**r);
 for(const [a,b,c] of L){if(!a||!b||a===b||c!==(a^b))throw Error('not a line');load[a]++;load[b]++;load[c]++}
 const count=Math.floor(l*(2**r-1)/3)-((r%2===1&&l%3===1)?1:0);
 if(L.length!==count||Math.max(...load)>l)throw Error('packing');
 checked++
}
console.log({checked});