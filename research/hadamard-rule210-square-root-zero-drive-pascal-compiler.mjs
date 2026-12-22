// Exact arithmetic replay for Rule 210 directional inverse zero drive.
const req=x=>{if(!x)throw Error('check failed')};
const g=2,F=[0,1].map(b=>Array.from({length:4},(_,s)=>((s&1)<<1)|(b^(g>>s&1))));
function direct(w,l,m){let a=[l,m,...w,0,0],out=[];for(let i=2;i<a.length;i++)out.push(a[i]^((a[i-2]^1)&a[i-1]));while(out.at(-1)===0)out.pop();return out}
function W(L){return Array.from({length:L},(_,i)=>+(i===L-1||(L-i)%2===0))}
const eq=(a,b)=>a.join('')===b.join('');
req(direct([1],0,1).length===0);
for(let L=1;L<=256;L++){
 let w=W(L+1),u=direct(w,w[0]?1:0,w[0]?0:1);
 req(eq(u,Array(L).fill(1)));
 let m=Math.floor((L-1)/2);for(let s=1;s<=m;s++){let r=m-s+1,b=(r&m)===r?1:0;u=L%2===0?direct(u,1,1-b):direct(u,1-b,1)}
 req(eq(u,W(L)));
}
let S=new Set([0]),cache=new Map(),first={};
for(let k=1;k<=122;k++){
 let T=new Set(),max=0,maxWords=new Set();
 for(let a of S){
  let B=cache.get(a);if(!B){let n=a===0?0:32-Math.clz32(a);B=[];for(let s=0;s<4;s++){let w=0,j=s;for(let i=0;i<n+3;i++){j=F[(a>>>i)&1][j];if(j&1)w|=1<<i}if(!B.includes(w))B.push(w)}cache.set(a,B)}
  for(let w of B){T.add(w);let n=w===0?0:32-Math.clz32(w);if(n>max){max=n;maxWords=new Set()}if(n===max)maxWords.add(w)}
 }
 S=T;req(k>=Math.floor(max*max/4)+1&&k<Math.floor((max+1)**2/4)+1);
 if(!(max in first)){first[max]={k,words:[...maxWords].map(v=>v.toString(2).split('').reverse().join(''))};req(maxWords.size===1&&first[max].words[0]===W(max).join(''))}
 if(k===122)req(T.size===312138&&max===22);
}
console.log('256 constructive staircase descent controls and all physical waveform sets k<=122',first);
// Single-layer Rule210 inverse minimal reset language; exact through all binary words length 16.
const parts=M=>{let c={};for(let a of M)c[a]=(c[a]||0)+1;return Object.values(c).sort().join(',')};
for(let n=1;n<=16;n++){let count=0;for(let k=0;k<2**n;k++){let w=k.toString(2).padStart(n,'0'),M=[0,1,2,3];for(let x of w)M=M.map(z=>F[Number(x)][z]);let reset=new Set(M).size===1;req(reset===/0(?:11)*0[01]/.test(w));if(!reset)count++;if(new Set(M).size===2){let t=w.indexOf('0');req(parts(M)===(t%2===1?'2,2':'1,3'))}}
 req(count===(n%2===0?3*2**(n/2)-2:2**((n-1)/2+2)-2));
}
console.log('Rule 210 reset language and kernel type counts verified through length 16');
